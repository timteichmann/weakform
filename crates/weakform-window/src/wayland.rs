//! A client of the Wayland protocol.
//!
//! Numbers have the byte order of the machine. Interfaces are given to objects by their
//! numbers, of which the client chooses those of its own objects.

use std::collections::{HashMap, VecDeque};
use std::ffi::OsString;
use std::fs::File;
use std::io::{self, Read, Write};
use std::os::fd::{AsFd, OwnedFd};
use std::os::unix::ffi::OsStringExt;
use std::os::unix::fs::FileExt;
use std::os::unix::net::UnixStream;
use std::path::PathBuf;
use std::sync::Arc;
use std::sync::mpsc::{Receiver, RecvTimeoutError, Sender, channel};
use std::time::{Duration, Instant};

use weakform_render::Image;
use weakform_ui::{Button, Command, Decoration, Event, Modifiers, Pointer};

use crate::border::{Border, SHADOW};
use crate::keymap::{Keymap, State};
use crate::{Happening, Window, border, sockets};

/// What arrives at the main thread.
enum Arrival {
    Data(Vec<u8>, Vec<OwnedFd>),
    Wake,
    /// The content of the clipboard.
    Pasted(String),
    /// Addresses of files that were dropped, from an offer.
    Dropped(String, u32),
    Lost(io::Error),
}

/// What an object is, which decides on the meaning of its events.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    Registry,
    /// Something that sends no events that matter here.
    Silent,
    /// Tells when all earlier requests have been handled.
    Barrier,
    /// Tells when the next image is wanted.
    Frame,
    Buffer,
    Surface,
    Output,
    Seat,
    Pointer,
    Keyboard,
    Shell,
    ShellSurface,
    Toplevel,
    Decoration,
    Scale,
    DataDevice,
    Offer,
    Source,
}

/// Something that the compositor offers, with its number and version.
#[derive(Clone, Debug)]
struct Global {
    number: u32,
    interface: String,
    version: u32,
}

/// The numbers of objects, which are 0 where the compositor lacks something.
#[derive(Debug, Default)]
struct Objects {
    registry: u32,
    compositor: u32,
    memory: u32,
    seat: u32,
    pointer: u32,
    keyboard: u32,
    shell: u32,
    data_manager: u32,
    data_device: u32,
    source: u32,
    cursor_manager: u32,
    cursor_device: u32,
    surface: u32,
    shell_surface: u32,
    toplevel: u32,
    decoration: u32,
    viewport: u32,
    cursor_surface: u32,
}

/// Memory for an image that is shared with the compositor.
struct Buffer {
    id: u32,
    file: File,
    size: [usize; 2],
    border: Option<Border>,
    /// What was drawn into it.
    image: Option<Image>,
    /// Whether the compositor still reads it.
    is_busy: bool,
}

/// A key that is held down.
struct Repeat {
    code: u32,
    event: Event,
    next: Instant,
}

/// What a pointer did since its last frame.
#[derive(Default)]
struct Turned {
    /// Steps of the wheel and the distance of a movement on a touchpad.
    steps: f64,
    distance: f64,
}

pub struct Client {
    socket: UnixStream,
    arrivals: Receiver<Arrival>,
    sender: Sender<Arrival>,
    /// Requests that have not been sent.
    out: Vec<u8>,
    /// The beginning of an event whose rest has not arrived.
    rest: Vec<u8>,
    /// Files that belong to events in their order.
    files: VecDeque<OwnedFd>,
    kinds: HashMap<u32, Kind>,
    next_id: u32,
    /// Numbers of objects that are gone.
    free_ids: Vec<u32>,
    globals: Vec<Global>,
    objects: Objects,
    compositor_version: u32,
    /// The barrier that was reached last.
    reached: u32,
    /// Factors of the outputs, and those on which the window is.
    outputs: HashMap<u32, i32>,
    entered: Vec<u32>,
    buffers: Vec<Buffer>,
    /// Whether the window may show something yet.
    is_configured: bool,
    /// Whether the last configuration was used for what is shown.
    is_agreed: bool,
    /// What the compositor announced for the next configuration.
    wanted: ([i32; 2], u8),
    /// The largest size that fits on the screen, or 0 where it is not known.
    bounds: [i32; 2],
    /// Bits for the states that change the look: maximized, full, active and tiled.
    states: u8,
    /// Width and height in units.
    units: [f64; 2],
    /// The size without the influence of maximizing.
    usual_units: [f64; 2],
    scale: f64,
    /// Whether the scale is one that the compositor calculates itself.
    has_exact_scale: bool,
    /// Whether the compositor draws a title bar.
    is_decorated: bool,
    /// Units, scale and border that the compositor knows.
    described: Option<([f64; 2], f64, Option<Border>)>,
    /// The buffer that was shown last, if it still fits.
    shown: Option<u32>,
    is_drawing: bool,
    keymap: Keymap,
    state: State,
    repeat: Option<Repeat>,
    /// Repetitions per second, and the time before the first one in milliseconds.
    rate: [i32; 2],
    /// The last press of a button or key, which proves that the user wants something.
    serial: u32,
    enter_serial: u32,
    /// Where the pointer is if it is above the window, from the edge of its content.
    position: Option<[f64; 2]>,
    /// Buttons that were pressed above the content.
    held: Vec<Button>,
    turned: Turned,
    pointer: Pointer,
    /// The shape that the compositor shows.
    cursor: Option<Shape>,
    /// Kinds of data of each offer.
    offers: HashMap<u32, Vec<String>>,
    selection: Option<u32>,
    /// The offer of what is dragged across the window, and whether it can be taken.
    dragged: Option<u32>,
    is_welcome: bool,
    copied: String,
}

/// What the pointer looks like, also at the edges of the window.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Shape {
    Usual(Pointer),
    /// An edge of the window, with the numbers that the protocol gives them.
    Edge(u32),
}

const MAXIMIZED: u8 = 1;
const FULL: u8 = 2;
const ACTIVE: u8 = 4;
const TILED: u8 = 8;

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

/// A request without its length.
struct Request(Vec<u8>);

impl Request {
    fn new(object: u32, code: u16) -> Self {
        let mut bytes = object.to_ne_bytes().to_vec();
        bytes.extend(u32::from(code).to_ne_bytes());
        Request(bytes)
    }

    fn u32(mut self, value: u32) -> Self {
        self.0.extend(value.to_ne_bytes());
        self
    }

    fn i32(self, value: i32) -> Self {
        self.u32(value.cast_unsigned())
    }

    fn text(mut self, text: &str) -> Self {
        self = self.u32(text.len() as u32 + 1);
        self.0.extend(text.as_bytes());
        self.0.push(0);
        self.0.resize(self.0.len().next_multiple_of(4), 0);
        self
    }

    fn finish(mut self) -> Vec<u8> {
        let length = (self.0.len() as u32) << 16;
        let code = u32_at(&self.0, 4);
        self.0[4..8].copy_from_slice(&(length | code).to_ne_bytes());
        self.0
    }
}

fn u32_at(bytes: &[u8], at: usize) -> u32 {
    let part = bytes.get(at..).and_then(|bytes| bytes.first_chunk());
    part.map_or(0, |part| u32::from_ne_bytes(*part))
}

/// The values of an event in their order.
struct Values<'a>(&'a [u8]);

impl Values<'_> {
    fn u32(&mut self) -> u32 {
        let value = u32_at(self.0, 0);
        self.0 = self.0.get(4..).unwrap_or_default();
        value
    }

    fn i32(&mut self) -> i32 {
        self.u32().cast_signed()
    }

    /// A number with a part after the point.
    fn fixed(&mut self) -> f64 {
        f64::from(self.i32()) / 256.0
    }

    fn array(&mut self) -> Vec<u8> {
        let length = self.u32() as usize;
        let data = self.0.get(..length).unwrap_or_default().to_vec();
        self.0 = self.0.get(length.next_multiple_of(4)..).unwrap_or_default();
        data
    }

    fn text(&mut self) -> String {
        let mut data = self.array();
        data.pop();
        String::from_utf8_lossy(&data).into_owned()
    }
}

/// Reads data until the connection ends.
fn listen(socket: &UnixStream, sender: &Sender<Arrival>) {
    loop {
        let mut bytes = vec![0; 1 << 16];
        let arrival = match sockets::receive(socket, &mut bytes) {
            Ok((0, _)) => Arrival::Lost(invalid("Display connection closed")),
            Ok((count, files)) => {
                bytes.truncate(count);
                Arrival::Data(bytes, files)
            }
            Err(error) => Arrival::Lost(error),
        };
        let is_lost = matches!(arrival, Arrival::Lost(_));
        if sender.send(arrival).is_err() || is_lost {
            return;
        }
    }
}

/// A file in memory without a name.
fn shared_file(length: usize) -> io::Result<File> {
    let directory = std::env::var_os("XDG_RUNTIME_DIR").map(PathBuf::from);
    let directory = directory.unwrap_or_else(std::env::temp_dir);
    let mut number = 0;
    let (path, file) = loop {
        let name = format!("weakform-{}-{number}", std::process::id());
        let path = directory.join(name);
        let mut options = File::options();
        match options.read(true).write(true).create_new(true).open(&path) {
            Ok(file) => break (path, file),
            Err(error) if error.kind() == io::ErrorKind::AlreadyExists => number += 1,
            Err(error) => return Err(error),
        }
    };
    std::fs::remove_file(path)?;
    file.set_len(length as u64)?;
    Ok(file)
}

impl Client {
    /// Opens a window on the display that the environment names, or returns nothing if
    /// there is none.
    pub fn open(title: &str, size: [usize; 2]) -> Option<io::Result<Self>> {
        let name = PathBuf::from(std::env::var_os("WAYLAND_DISPLAY")?);
        let path = match std::env::var_os("XDG_RUNTIME_DIR") {
            Some(directory) => PathBuf::from(directory).join(name),
            None => name,
        };
        let socket = UnixStream::connect(path).ok()?;
        Some(Client::start(socket, title, size))
    }

    fn start(socket: UnixStream, title: &str, size: [usize; 2]) -> io::Result<Self> {
        let (sender, arrivals) = channel();
        let (input, copy) = (socket.try_clone()?, sender.clone());
        std::thread::spawn(move || listen(&input, &copy));
        let units = size.map(|size| size as f64);
        let mut client = Client {
            socket,
            arrivals,
            sender,
            out: Vec::new(),
            rest: Vec::new(),
            files: VecDeque::new(),
            kinds: HashMap::new(),
            next_id: 2,
            free_ids: Vec::new(),
            globals: Vec::new(),
            objects: Objects::default(),
            compositor_version: 0,
            reached: 0,
            outputs: HashMap::new(),
            entered: Vec::new(),
            buffers: Vec::new(),
            is_configured: false,
            is_agreed: false,
            wanted: ([0; 2], 0),
            bounds: [0; 2],
            states: ACTIVE,
            units,
            usual_units: units,
            scale: 1.0,
            has_exact_scale: false,
            is_decorated: false,
            described: None,
            shown: None,
            is_drawing: false,
            keymap: Keymap::default(),
            state: State::default(),
            repeat: None,
            rate: [25, 500],
            serial: 0,
            enter_serial: 0,
            position: None,
            held: Vec::new(),
            turned: Turned::default(),
            pointer: Pointer::Arrow,
            cursor: None,
            offers: HashMap::new(),
            selection: None,
            dragged: None,
            is_welcome: false,
            copied: String::new(),
        };
        client.objects.registry = client.new_id(Kind::Registry);
        client.send(Request::new(1, 1).u32(client.objects.registry));
        client.pass_barrier()?;
        client.bind_all()?;
        client.create(title)?;
        while !client.is_configured {
            client.wait_for_data()?;
        }
        Ok(client)
    }

    fn new_id(&mut self, kind: Kind) -> u32 {
        let id = self.free_ids.pop().unwrap_or_else(|| {
            self.next_id += 1;
            self.next_id - 1
        });
        self.kinds.insert(id, kind);
        id
    }

    fn send(&mut self, request: Request) {
        self.out.extend(request.finish());
    }

    fn flush(&mut self) -> io::Result<()> {
        let result = (&self.socket).write_all(&self.out);
        self.out.clear();
        // The compositor may have explained why it ended the connection.
        result.or_else(|error| self.wait_for_data().and(Err(error)))
    }

    fn send_with_file(&mut self, request: Request, file: impl AsFd) -> io::Result<()> {
        self.flush()?;
        let bytes = request.finish();
        let count = sockets::send(&self.socket, &bytes, file.as_fd())?;
        (&self.socket).write_all(&bytes[count..])
    }

    /// Waits until the compositor has handled all requests.
    fn pass_barrier(&mut self) -> io::Result<()> {
        let barrier = self.new_id(Kind::Barrier);
        self.send(Request::new(1, 0).u32(barrier));
        while self.reached != barrier {
            self.wait_for_data()?;
        }
        Ok(())
    }

    fn wait_for_data(&mut self) -> io::Result<()> {
        const PATIENCE: Duration = Duration::from_secs(10);
        if !self.out.is_empty() {
            self.flush()?;
        }
        let arrival = self.arrivals.recv_timeout(PATIENCE);
        let arrival = arrival.map_err(|_| invalid("Display not responding"))?;
        // Nobody can do anything with a window that is not visible yet.
        self.arrive(arrival, &mut Vec::new())
    }

    /// Creates an object for something that the compositor offers, or returns 0.
    fn bind(&mut self, interface: &str, version: u32, kind: Kind) -> u32 {
        let found = self.globals.iter().find(|g| g.interface == interface);
        match found.cloned() {
            Some(global) => self.bind_global(&global, version, kind),
            None => 0,
        }
    }

    fn bind_global(&mut self, global: &Global, version: u32, kind: Kind) -> u32 {
        let id = self.new_id(kind);
        let request = Request::new(self.objects.registry, 0).u32(global.number);
        let request = request.text(&global.interface);
        self.send(request.u32(version.min(global.version)).u32(id));
        id
    }

    fn bind_all(&mut self) -> io::Result<()> {
        let version = |name: &str| {
            let found = self.globals.iter().find(|g| g.interface == name);
            found.map_or(0, |global| global.version)
        };
        self.compositor_version = version("wl_compositor").min(6);
        self.objects.compositor = self.bind("wl_compositor", 6, Kind::Silent);
        self.objects.memory = self.bind("wl_shm", 1, Kind::Silent);
        self.objects.shell = self.bind("xdg_wm_base", 5, Kind::Shell);
        for (id, name) in [
            (self.objects.compositor, "wl_compositor"),
            (self.objects.memory, "wl_shm"),
            (self.objects.shell, "xdg_wm_base"),
        ] {
            if id == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    format!("Display protocol {name} not supported"),
                ));
            }
        }
        self.objects.seat = self.bind("wl_seat", 8, Kind::Seat);
        let manager = self.bind("wl_data_device_manager", 3, Kind::Silent);
        self.objects.data_manager = manager;
        if manager != 0 && self.objects.seat != 0 {
            self.objects.data_device = self.new_id(Kind::DataDevice);
            let request = Request::new(manager, 1).u32(self.objects.data_device);
            self.send(request.u32(self.objects.seat));
        }
        self.objects.cursor_manager = self.bind("wp_cursor_shape_manager_v1", 1, Kind::Silent);
        for global in self.globals.clone() {
            if global.interface == "wl_output" {
                self.bind_output(&global);
            }
        }
        Ok(())
    }

    fn bind_output(&mut self, global: &Global) {
        let output = self.bind_global(global, 2, Kind::Output);
        self.outputs.insert(output, 1);
    }

    fn create(&mut self, title: &str) -> io::Result<()> {
        const SMALLEST: [i32; 2] = [640, 420];
        let surface = self.new_id(Kind::Surface);
        self.objects.surface = surface;
        self.send(Request::new(self.objects.compositor, 0).u32(surface));
        let viewporter = self.bind("wp_viewporter", 1, Kind::Silent);
        let scales = self.bind("wp_fractional_scale_manager_v1", 1, Kind::Silent);
        if viewporter != 0 && scales != 0 {
            self.has_exact_scale = true;
            self.objects.viewport = self.new_id(Kind::Silent);
            let request = Request::new(viewporter, 1).u32(self.objects.viewport);
            self.send(request.u32(surface));
            let scale = self.new_id(Kind::Scale);
            self.send(Request::new(scales, 1).u32(scale).u32(surface));
        }
        self.objects.shell_surface = self.new_id(Kind::ShellSurface);
        let request = Request::new(self.objects.shell, 2);
        self.send(request.u32(self.objects.shell_surface).u32(surface));
        self.objects.toplevel = self.new_id(Kind::Toplevel);
        let toplevel = self.objects.toplevel;
        self.send(Request::new(self.objects.shell_surface, 1).u32(toplevel));
        self.send(Request::new(toplevel, 2).text(title));
        self.send(Request::new(toplevel, 3).text("weakform"));
        let [width, height] = SMALLEST;
        self.send(Request::new(toplevel, 8).i32(width).i32(height));
        let decorations = self.bind("zxdg_decoration_manager_v1", 1, Kind::Silent);
        if decorations != 0 {
            const BY_SERVER: u32 = 2;
            self.objects.decoration = self.new_id(Kind::Decoration);
            let request = Request::new(decorations, 1).u32(self.objects.decoration);
            self.send(request.u32(toplevel));
            self.send(Request::new(self.objects.decoration, 1).u32(BY_SERVER));
        }
        // Without an image, this asks for the configuration.
        self.send(Request::new(surface, 6));
        self.flush()
    }

    /// The border that this program has to draw itself.
    fn border(&self) -> Option<Border> {
        let is_free = self.states & (MAXIMIZED | FULL | TILED) == 0;
        (!self.is_decorated && is_free).then_some(Border {
            scale: self.scale,
            is_active: self.states & ACTIVE != 0,
        })
    }

    /// Width of the border in units.
    fn margin(&self) -> f64 {
        self.border().map_or(0.0, |_| SHADOW)
    }

    /// The size of the content in pixels.
    fn pixels(&self) -> [usize; 2] {
        self.units
            .map(|size| (size * self.scale).round().max(1.0) as usize)
    }

    fn create_buffer(
        &mut self,
        size: [usize; 2],
        border: Option<Border>,
        has_alpha: bool,
    ) -> io::Result<Buffer> {
        const WITH_ALPHA: u32 = 0;
        const OPAQUE: u32 = 1;
        let [width, height] = size;
        let file = shared_file(4 * width * height)?;
        let pool = self.new_id(Kind::Silent);
        let length = i32::try_from(4 * width * height);
        let length = length.map_err(|_| invalid("Window too large"))?;
        let request = Request::new(self.objects.memory, 0).u32(pool).i32(length);
        self.send_with_file(request, &file)?;
        let id = self.new_id(Kind::Buffer);
        let request = Request::new(pool, 0).u32(id).i32(0);
        let request = request.i32(width as i32).i32(height as i32);
        let format = if has_alpha { WITH_ALPHA } else { OPAQUE };
        self.send(request.i32(4 * width as i32).u32(format));
        self.send(Request::new(pool, 1));
        Ok(Buffer {
            id,
            file,
            size,
            border,
            image: None,
            is_busy: false,
        })
    }

    /// Tells the compositor which part of the image is the window.
    fn describe_shape(&mut self) {
        let surface = self.objects.surface;
        let margin = self.margin();
        let [width, height] = self.units.map(|size| size.round() as i32);
        let edge = margin.round() as i32;
        let request = Request::new(self.objects.shell_surface, 3)
            .i32(edge)
            .i32(edge);
        self.send(request.i32(width).i32(height));
        let [all_width, all_height] = [width, height].map(|size| size + 2 * edge);
        if self.has_exact_scale {
            let request = Request::new(self.objects.viewport, 2);
            self.send(request.i32(all_width).i32(all_height));
        } else if self.compositor_version >= 3 {
            self.send(Request::new(surface, 8).i32(self.scale.round() as i32));
        }
        // Clicks into the shadow belong to what is below, except near the edge.
        let reach = edge.min(border::REACH as i32);
        let region = self.new_id(Kind::Silent);
        self.send(Request::new(self.objects.compositor, 1).u32(region));
        let request = Request::new(region, 1).i32(edge - reach).i32(edge - reach);
        self.send(request.i32(width + 2 * reach).i32(height + 2 * reach));
        self.send(Request::new(surface, 5).u32(region));
        self.send(Request::new(region, 0));
    }

    fn arrive(&mut self, arrival: Arrival, happenings: &mut Vec<Happening>) -> io::Result<()> {
        match arrival {
            Arrival::Data(bytes, files) => {
                self.files.extend(files);
                self.rest.extend(bytes);
                let mut data = std::mem::take(&mut self.rest);
                let mut start = 0;
                while data.len() >= start + 8 {
                    let head = u32_at(&data, start + 4);
                    let length = (head >> 16) as usize;
                    if length < 8 {
                        return Err(invalid("Invalid display event"));
                    }
                    let Some(event) = data.get(start..start + length) else {
                        break;
                    };
                    let object = u32_at(event, 0);
                    let code = (head & 0xffff) as u16;
                    self.handle(object, code, Values(&event[8..]), happenings)?;
                    start += length;
                }
                self.rest = data.split_off(start);
                Ok(())
            }
            Arrival::Wake => {
                happenings.push(Happening::Other);
                Ok(())
            }
            Arrival::Pasted(text) => {
                happenings.push(Happening::Input(Event::Pasted(text)));
                Ok(())
            }
            Arrival::Dropped(text, offer) => {
                const FINISH: u16 = 3;
                self.send(Request::new(offer, FINISH));
                self.forget_offer(offer);
                let paths = dropped_paths(&text).into_iter().take(1);
                happenings.extend(paths.map(|path| Happening::Input(Event::Dropped(path))));
                Ok(())
            }
            Arrival::Lost(error) => Err(error),
        }
    }

    fn forget_offer(&mut self, offer: u32) {
        self.offers.remove(&offer);
        self.kinds.remove(&offer);
        self.send(Request::new(offer, 2));
    }

    /// Tells whether what is dragged across the window can be dropped here.
    fn answer_drag(&mut self, serial: u32, offer: u32) {
        const COPY: u32 = 1;
        let has_files = |kinds: &Vec<String>| kinds.iter().any(|kind| kind == FILES);
        self.dragged = Some(offer);
        self.is_welcome = false;
        // Older versions have no way to say that the files are only read.
        let is_manager = |global: &&Global| global.interface == "wl_data_device_manager";
        let version = self
            .globals
            .iter()
            .find(is_manager)
            .map_or(0, |g| g.version);
        if version >= 3 && self.offers.get(&offer).is_some_and(has_files) {
            self.send(Request::new(offer, 0).u32(serial).text(FILES));
            self.send(Request::new(offer, 4).u32(COPY).u32(COPY));
        } else {
            self.send(Request::new(offer, 0).u32(serial).u32(0));
        }
    }

    /// Reads what an offer has to give, which arrives later.
    fn receive(
        &mut self,
        offer: u32,
        kind: &str,
        arrival: impl FnOnce(String) -> Arrival + Send + 'static,
    ) -> io::Result<()> {
        let (mut reader, writer) = io::pipe()?;
        self.send_with_file(Request::new(offer, 1).text(kind), &writer)?;
        let sender = self.sender.clone();
        // The other program may be slow, or this one.
        std::thread::spawn(move || {
            let mut data = Vec::new();
            if reader.read_to_end(&mut data).is_ok() {
                let text = String::from_utf8_lossy(&data).into_owned();
                let _ = sender.send(arrival(text));
            }
        });
        Ok(())
    }

    fn handle(
        &mut self,
        object: u32,
        code: u16,
        mut values: Values,
        happenings: &mut Vec<Happening>,
    ) -> io::Result<()> {
        if object == 1 {
            if code == 1 {
                let id = values.u32();
                self.kinds.remove(&id);
                self.free_ids.push(id);
                return Ok(());
            }
            let (object, number, text) = (values.u32(), values.u32(), values.text());
            let kind = self.kinds.get(&object);
            return Err(invalid(format!(
                "Display error {number} of {kind:?}: {text}"
            )));
        }
        let Some(kind) = self.kinds.get(&object).copied() else {
            return Ok(());
        };
        match (kind, code) {
            (Kind::Registry, 0) => {
                let (number, interface) = (values.u32(), values.text());
                let version = values.u32();
                let global = Global {
                    number,
                    interface,
                    version,
                };
                // Screens can be added at any time.
                if self.objects.surface != 0 && global.interface == "wl_output" {
                    self.bind_output(&global);
                }
                self.globals.push(global);
            }
            (Kind::Barrier, _) => self.reached = object,
            (Kind::Frame, _) => {
                self.is_drawing = false;
                happenings.push(Happening::Other);
            }
            (Kind::Buffer, _) => {
                if let Some(buffer) = self.buffers.iter_mut().find(|b| b.id == object) {
                    buffer.is_busy = false;
                    happenings.push(Happening::Other);
                } else {
                    self.send(Request::new(object, 0));
                }
            }
            (Kind::Surface, 0) => {
                self.entered.push(values.u32());
                self.follow_outputs(happenings);
            }
            (Kind::Surface, 1) => {
                let output = values.u32();
                self.entered.retain(|other| *other != output);
                self.follow_outputs(happenings);
            }
            (Kind::Surface, 2) if !self.has_exact_scale => {
                self.set_scale(f64::from(values.i32()), happenings);
            }
            (Kind::Output, 3) => {
                self.outputs.insert(object, values.i32());
                self.follow_outputs(happenings);
            }
            (Kind::Scale, 0) => self.set_scale(f64::from(values.u32()) / 120.0, happenings),
            (Kind::Shell, 0) => self.send(Request::new(object, 3).u32(values.u32())),
            (Kind::ShellSurface, 0) => {
                self.send(Request::new(object, 4).u32(values.u32()));
                self.configure();
                happenings.push(Happening::Other);
            }
            (Kind::Toplevel, 0) => {
                let size = [values.i32(), values.i32()];
                let states = values.array();
                let states = states.as_chunks().0.iter().map(|s| u32::from_ne_bytes(*s));
                let bits = states.map(|state| match state {
                    1 => MAXIMIZED,
                    2 => FULL,
                    4 => ACTIVE,
                    5..=8 => TILED,
                    _ => 0,
                });
                self.wanted = (size, bits.fold(0, |all, bit| all | bit));
            }
            (Kind::Toplevel, 1) => happenings.push(Happening::Closing),
            (Kind::Toplevel, 2) => self.bounds = [values.i32(), values.i32()],
            (Kind::Decoration, 0) => self.is_decorated = values.u32() == 2,
            (Kind::Seat, 0) => self.use_devices(values.u32(), happenings),
            (Kind::Pointer, _) => self.handle_pointer(code, values, happenings),
            (Kind::Keyboard, _) => self.handle_keyboard(code, values, happenings)?,
            (Kind::DataDevice, 0) => {
                let offer = values.u32();
                self.kinds.insert(offer, Kind::Offer);
                self.offers.insert(offer, Vec::new());
            }
            (Kind::DataDevice, 5) => {
                let offer = Some(values.u32()).filter(|offer| *offer != 0);
                let old = std::mem::replace(&mut self.selection, offer);
                if let Some(old) = old.filter(|old| Some(*old) != offer) {
                    self.forget_offer(old);
                }
            }
            (Kind::DataDevice, 1) => {
                let serial = values.u32();
                // The surface and the position
                let _ = (values.u32(), values.u32(), values.u32());
                match values.u32() {
                    0 => (),
                    offer => self.answer_drag(serial, offer),
                }
            }
            (Kind::DataDevice, 2) => {
                if let Some(offer) = self.dragged.take() {
                    self.forget_offer(offer);
                }
            }
            (Kind::DataDevice, 4) => {
                if let Some(offer) = self.dragged.take() {
                    if self.is_welcome {
                        self.receive(offer, FILES, move |text| Arrival::Dropped(text, offer))?;
                    } else {
                        self.forget_offer(offer);
                    }
                }
            }
            (Kind::Offer, 2) if self.dragged == Some(object) => {
                self.is_welcome = values.u32() != 0;
            }
            (Kind::Offer, 0) => {
                if let Some(kinds) = self.offers.get_mut(&object) {
                    kinds.push(values.text());
                }
            }
            (Kind::Source, 1) => {
                if let Some(file) = self.files.pop_front() {
                    let text = self.copied.clone();
                    // The other program may be slow, or stop reading.
                    std::thread::spawn(move || File::from(file).write_all(text.as_bytes()));
                }
            }
            (Kind::Source, 2) => {
                self.send(Request::new(object, 1));
                if self.objects.source == object {
                    self.objects.source = 0;
                }
            }
            _ => (),
        }
        Ok(())
    }

    /// Takes the largest scale of the outputs that show the window, if the compositor
    /// does not say itself what it wants.
    fn follow_outputs(&mut self, happenings: &mut Vec<Happening>) {
        if self.has_exact_scale || self.compositor_version >= 6 {
            return;
        }
        let scales = self.entered.iter().filter_map(|id| self.outputs.get(id));
        if let Some(scale) = scales.max() {
            self.set_scale(f64::from(*scale), happenings);
        }
    }

    fn set_scale(&mut self, scale: f64, happenings: &mut Vec<Happening>) {
        let scale = scale.clamp(0.5, 8.0);
        if scale != self.scale {
            self.scale = scale;
            happenings.push(Happening::Other);
        }
    }

    /// Uses the size and the states that the compositor announced.
    fn configure(&mut self) {
        let ([width, height], states) = self.wanted;
        self.is_configured = true;
        self.is_agreed = false;
        self.states = states;
        // Without a size, the window may choose it.
        let wanted = |new: i32, own: f64, bound: i32| match (new, bound) {
            (1.., _) => f64::from(new),
            (_, 1..) => own.min(f64::from(bound)),
            _ => own,
        };
        let [own_width, own_height] = self.usual_units;
        let [most_width, most_height] = self.bounds;
        self.units = [
            wanted(width, own_width, most_width),
            wanted(height, own_height, most_height),
        ];
        if states & (MAXIMIZED | FULL | TILED) == 0 {
            self.usual_units = self.units;
        }
    }

    /// Asks for the devices that exist. Those that vanish, as when the computer sleeps, never
    /// work again and are replaced when they return.
    fn use_devices(&mut self, capabilities: u32, happenings: &mut Vec<Happening>) {
        let seat = self.objects.seat;
        if capabilities & 1 == 0 && self.objects.pointer != 0 {
            let cursor_device = std::mem::take(&mut self.objects.cursor_device);
            if cursor_device != 0 {
                self.send(Request::new(cursor_device, 0));
            }
            let pointer = std::mem::take(&mut self.objects.pointer);
            self.dismiss(pointer, 1);
            self.position = None;
            self.release_buttons(happenings);
        }
        if capabilities & 2 == 0 && self.objects.keyboard != 0 {
            let keyboard = std::mem::take(&mut self.objects.keyboard);
            self.dismiss(keyboard, 0);
            self.release_keys(happenings);
        }
        if capabilities & 1 != 0 && self.objects.pointer == 0 {
            self.objects.pointer = self.new_id(Kind::Pointer);
            self.send(Request::new(seat, 0).u32(self.objects.pointer));
            if self.objects.cursor_manager != 0 {
                self.objects.cursor_device = self.new_id(Kind::Silent);
                let request = Request::new(self.objects.cursor_manager, 1);
                let request = request.u32(self.objects.cursor_device);
                self.send(request.u32(self.objects.pointer));
            }
        }
        if capabilities & 2 != 0 && self.objects.keyboard == 0 {
            self.objects.keyboard = self.new_id(Kind::Keyboard);
            self.send(Request::new(seat, 1).u32(self.objects.keyboard));
        }
    }

    /// Gives a device back with a request that old compositors do not know.
    fn dismiss(&mut self, device: u32, code: u16) {
        self.kinds.insert(device, Kind::Silent);
        let is_seat = |global: &&Global| global.interface == "wl_seat";
        if self
            .globals
            .iter()
            .find(is_seat)
            .is_some_and(|seat| seat.version >= 3)
        {
            self.send(Request::new(device, code));
        }
    }

    fn release_keys(&mut self, happenings: &mut Vec<Happening>) {
        self.repeat = None;
        self.state.modifiers = 0;
        happenings.push(Happening::Input(Event::Modifiers(Modifiers::default())));
    }

    /// The edge of the window at a position outside of it or just inside, as the protocol
    /// numbers them.
    fn edge(&self, [x, y]: [f64; 2]) -> u32 {
        const CORNER: f64 = 16.0;
        // There are no controls this close to the edge.
        const GRIP: f64 = 4.0;
        let [width, height] = self.units;
        let is_inside = |x: f64, size: f64| (GRIP..size - GRIP).contains(&x);
        if self.margin() == 0.0 || is_inside(x, width) && is_inside(y, height) {
            return 0;
        }
        let part = |x: f64, size: f64| {
            u32::from(x < CORNER) + 2 * u32::from(x >= CORNER && x > size - CORNER)
        };
        let (left, top) = (part(x, width), part(y, height));
        top + 4 * left
    }

    fn handle_pointer(&mut self, code: u16, mut values: Values, happenings: &mut Vec<Happening>) {
        const LEFT: u32 = 0x110;
        let mut input = |event: Event| happenings.push(Happening::Input(event));
        match code {
            0 | 2 => {
                if code == 0 {
                    self.enter_serial = values.u32();
                    self.cursor = None;
                }
                // The surface or the time
                values.u32();
                let margin = self.margin();
                let position = [values.fixed() - margin, values.fixed() - margin];
                self.position = Some(position);
                if self.edge(position) == 0 || !self.held.is_empty() {
                    input(Event::Moved(position));
                } else {
                    // Nothing below the edge reacts.
                    input(Event::Moved([-1e4; 2]));
                }
                self.show_cursor();
            }
            1 => {
                self.position = None;
                self.release_buttons(happenings);
                happenings.push(Happening::Input(Event::Moved([-1e4; 2])));
            }
            3 => {
                let serial = values.u32();
                values.u32();
                let (button, is_pressed) = (values.u32(), values.u32() == 1);
                if is_pressed {
                    self.serial = serial;
                }
                let edge = self.position.map_or(0, |position| self.edge(position));
                if edge != 0 && self.held.is_empty() {
                    if button == LEFT && is_pressed {
                        let request = Request::new(self.objects.toplevel, 6);
                        let request = request.u32(self.objects.seat).u32(serial);
                        self.send(request.u32(edge));
                    }
                    return;
                }
                let button = match button {
                    LEFT => Button::Left,
                    0x111 => Button::Right,
                    0x112 => Button::Middle,
                    _ => return,
                };
                let was_held = self.held.contains(&button);
                if is_pressed && !was_held {
                    self.held.push(button);
                    input(Event::Pressed(button));
                } else if !is_pressed && was_held {
                    self.held.retain(|other| *other != button);
                    input(Event::Released(button));
                }
            }
            4 => {
                values.u32();
                if values.u32() == 0 {
                    self.turned.distance += values.fixed();
                }
            }
            // Whole steps of a wheel, or parts of them
            8 if values.u32() == 0 => self.turned.steps += f64::from(values.i32()),
            9 if values.u32() == 0 => self.turned.steps += f64::from(values.i32()) / 120.0,
            5 => {
                /// How far the content moves with one step, which it does by itself on a
                /// touchpad.
                const STEP: f64 = 60.0;
                let Turned { steps, distance } = std::mem::take(&mut self.turned);
                let turns = if steps == 0.0 { distance / STEP } else { steps };
                if turns != 0.0 {
                    input(Event::Scrolled(-turns));
                }
            }
            _ => (),
        }
    }

    fn release_buttons(&mut self, happenings: &mut Vec<Happening>) {
        for button in std::mem::take(&mut self.held) {
            happenings.push(Happening::Input(Event::Released(button)));
        }
    }

    fn handle_keyboard(
        &mut self,
        code: u16,
        mut values: Values,
        happenings: &mut Vec<Happening>,
    ) -> io::Result<()> {
        match code {
            0 => {
                values.u32();
                let file = self.files.pop_front().map(File::from);
                let mut text = vec![0; values.u32() as usize];
                if let Some(file) = file {
                    file.read_exact_at(&mut text, 0)?;
                    self.keymap = Keymap::read(&String::from_utf8_lossy(&text));
                }
            }
            2 => self.release_keys(happenings),
            3 => {
                /// Between the numbers of the system and those of the keymap.
                const OFFSET: u32 = 8;
                let serial = values.u32();
                values.u32();
                let (code, is_pressed) = (values.u32().saturating_add(OFFSET), values.u32() == 1);
                if !is_pressed {
                    self.repeat.take_if(|repeat| repeat.code == code);
                    return Ok(());
                }
                self.serial = serial;
                if let Some(event) = self.keymap.press(code, self.state) {
                    let [rate, delay] = self.rate.map(|x| x.max(0).cast_unsigned());
                    self.repeat = (rate > 0).then(|| Repeat {
                        code,
                        event: event.clone(),
                        next: Instant::now() + Duration::from_millis(u64::from(delay)),
                    });
                    happenings.push(Happening::Input(event));
                }
            }
            4 => {
                values.u32();
                let bits = values.u32() | values.u32() | values.u32();
                let old = self.state.modifiers();
                self.state = State {
                    modifiers: bits as u16,
                    group: values.u32() as usize,
                };
                let new = self.state.modifiers();
                if new != old {
                    happenings.push(Happening::Input(Event::Modifiers(new)));
                    // A shortcut must not go on as text.
                    self.repeat = None;
                }
            }
            5 => self.rate = [values.i32(), values.i32()],
            _ => (),
        }
        Ok(())
    }

    /// Adds the events of a key that is held.
    fn repeat_key(&mut self, happenings: &mut Vec<Happening>) {
        let now = Instant::now();
        let interval = Duration::from_secs(1) / self.rate[0].max(1).cast_unsigned();
        if let Some(repeat) = self.repeat.as_mut().filter(|repeat| repeat.next <= now) {
            // A slow frame is no reason to catch up later.
            repeat.next = now + interval;
            happenings.push(Happening::Input(repeat.event.clone()));
        }
    }

    /// Makes the compositor show the right pointer.
    fn show_cursor(&mut self) {
        let Some(position) = self.position else {
            return;
        };
        let shape = match self.edge(position) {
            edge if edge != 0 && self.held.is_empty() => Shape::Edge(edge),
            _ => Shape::Usual(self.pointer),
        };
        if self.cursor == Some(shape) {
            return;
        }
        self.cursor = Some(shape);
        if self.objects.cursor_device != 0 {
            let number = match shape {
                Shape::Usual(Pointer::Arrow) => 1,
                Shape::Usual(Pointer::Hand) => 4,
                Shape::Usual(Pointer::Text) => 9,
                Shape::Usual(Pointer::Horizontal) => 30,
                Shape::Usual(Pointer::Vertical) => 31,
                // Upper and lower, left and right, and the corners
                Shape::Edge(1 | 2) => 27,
                Shape::Edge(4 | 8) => 26,
                Shape::Edge(6 | 9) => 28,
                Shape::Edge(_) => 29,
            };
            let request = Request::new(self.objects.cursor_device, 1);
            self.send(request.u32(self.enter_serial).u32(number));
        } else if let Err(error) = self.draw_cursor(shape) {
            // Another pointer remains visible, which is no reason to stop.
            debug_assert!(false, "{error}");
        }
    }

    /// Shows a pointer that is drawn here.
    fn draw_cursor(&mut self, shape: Shape) -> io::Result<()> {
        let scale = self.scale.ceil();
        let (size, spot, pixels) = border::cursor(shape, scale);
        let buffer = self.create_buffer([size; 2], None, true)?;
        buffer.file.write_all_at(&pixels, 0)?;
        if self.objects.cursor_surface == 0 {
            self.objects.cursor_surface = self.new_id(Kind::Silent);
            let request = Request::new(self.objects.compositor, 0);
            self.send(request.u32(self.objects.cursor_surface));
        }
        let surface = self.objects.cursor_surface;
        if self.compositor_version >= 3 {
            self.send(Request::new(surface, 8).i32(scale as i32));
        }
        self.send(Request::new(surface, 1).u32(buffer.id).i32(0).i32(0));
        let request = Request::new(surface, 2).i32(0).i32(0);
        self.send(request.i32(i32::MAX).i32(i32::MAX));
        self.send(Request::new(surface, 6));
        let request = Request::new(self.objects.pointer, 0).u32(self.enter_serial);
        self.send(request.u32(surface).i32(spot[0]).i32(spot[1]));
        Ok(())
    }
}

impl Window for Client {
    fn waker(&self) -> Arc<dyn Fn() + Send + Sync> {
        let sender = self.sender.clone();
        Arc::new(move || {
            // Without a receiver, the window is closed already.
            let _ = sender.send(Arrival::Wake);
        })
    }

    fn size(&self) -> [usize; 2] {
        self.pixels()
    }

    fn scale(&self) -> f64 {
        self.scale
    }

    fn is_drawing(&self) -> bool {
        self.is_drawing
    }

    fn wait(&mut self, patience: Duration) -> io::Result<Vec<Happening>> {
        if !self.out.is_empty() {
            self.flush()?;
        }
        let mut happenings = Vec::new();
        let now = Instant::now();
        let until = self.repeat.as_ref().map(|repeat| repeat.next);
        let until = until.map_or(patience, |next| patience.min(next - now));
        match self.arrivals.recv_timeout(until) {
            Ok(arrival) => self.arrive(arrival, &mut happenings)?,
            Err(RecvTimeoutError::Timeout) => (),
            Err(RecvTimeoutError::Disconnected) => return Err(invalid("Display connection lost")),
        }
        while let Ok(arrival) = self.arrivals.try_recv() {
            self.arrive(arrival, &mut happenings)?;
        }
        self.repeat_key(&mut happenings);
        // Answers to the compositor must not wait for the next frame.
        if !self.out.is_empty() {
            self.flush()?;
        }
        Ok(happenings)
    }

    fn show(&mut self, image: &Image) -> io::Result<()> {
        let border = self.border();
        let size = [image.width, image.height];
        // The window has changed since the image was made, and the next one fits.
        if size != self.pixels() {
            return Ok(());
        }
        let edge = border.map_or(0, |border| border.pixels());
        let all = size.map(|size| size + 2 * edge);
        let fits = |buffer: &Buffer| buffer.size == all && buffer.border == border;
        for buffer in std::mem::take(&mut self.buffers) {
            if fits(&buffer) {
                self.buffers.push(buffer);
            } else {
                self.shown = None;
                // The compositor releases the others later.
                if !buffer.is_busy {
                    self.send(Request::new(buffer.id, 0));
                }
            }
        }
        let rows = |old: Option<&Image>| {
            let is_changed = |row: &usize| {
                let range = row * size[0]..(row + 1) * size[0];
                old.is_none_or(|old| old.pixels[range.clone()] != image.pixels[range])
            };
            let first = (0..size[1]).find(is_changed)?;
            let last = (first..size[1]).rev().find(is_changed)?;
            Some(first..last + 1)
        };
        let is_agreed = std::mem::replace(&mut self.is_agreed, true);
        let shown = self.buffers.iter().find(|b| Some(b.id) == self.shown);
        // The same number of pixels can have another size on the screen.
        let shape = Some((self.units, self.scale, border));
        let is_new = shown.is_none() || self.described != shape;
        let changed = rows(shown.and_then(|buffer| buffer.image.as_ref()));
        if is_new {
            self.described = shape;
            self.describe_shape();
        }
        let Some(changed) = changed else {
            if is_new || !is_agreed {
                self.send(Request::new(self.objects.surface, 6));
            }
            return self.flush();
        };
        let index = match self.buffers.iter().position(|buffer| !buffer.is_busy) {
            Some(index) => index,
            None => {
                let buffer = self.create_buffer(all, border, border.is_some())?;
                self.buffers.push(buffer);
                self.buffers.len() - 1
            }
        };
        let buffer = &mut self.buffers[index];
        if let Some(new) = rows(buffer.image.as_ref()) {
            let part = new.start * size[0]..new.end * size[0];
            let drawn = match &mut buffer.image {
                Some(old) => {
                    old.pixels[part.clone()].copy_from_slice(&image.pixels[part]);
                    new.start + edge..new.end + edge
                }
                None => {
                    buffer.image = Some(image.clone());
                    0..all[1]
                }
            };
            let mut bytes = Vec::with_capacity(4 * all[0] * drawn.len());
            border::draw(image, border.as_ref(), drawn.clone(), &mut bytes);
            let start = 4 * all[0] * drawn.start;
            buffer.file.write_all_at(&bytes, start as u64)?;
        }
        buffer.is_busy = true;
        let id = buffer.id;
        let surface = self.objects.surface;
        self.send(Request::new(surface, 1).u32(id).i32(0).i32(0));
        let (top, height) = match is_new {
            true => (0, all[1]),
            false => (changed.start + edge, changed.len()),
        };
        if self.compositor_version >= 4 {
            let request = Request::new(surface, 9).i32(0).i32(top as i32);
            self.send(request.i32(all[0] as i32).i32(height as i32));
        } else {
            let request = Request::new(surface, 2).i32(0).i32(0);
            self.send(request.i32(i32::MAX).i32(i32::MAX));
        }
        let frame = self.new_id(Kind::Frame);
        self.send(Request::new(surface, 3).u32(frame));
        self.send(Request::new(surface, 6));
        self.shown = Some(id);
        self.is_drawing = true;
        self.flush()
    }

    fn set_title(&mut self, title: &str) -> io::Result<()> {
        self.send(Request::new(self.objects.toplevel, 2).text(title));
        Ok(())
    }

    fn set_pointer(&mut self, pointer: Pointer) -> io::Result<()> {
        self.pointer = pointer;
        self.show_cursor();
        Ok(())
    }

    fn copy(&mut self, text: String) -> io::Result<()> {
        self.copied = text;
        if self.objects.data_device == 0 {
            return Ok(());
        }
        let source = self.new_id(Kind::Source);
        self.send(Request::new(self.objects.data_manager, 0).u32(source));
        for kind in TEXT_KINDS {
            self.send(Request::new(source, 0).text(kind));
        }
        let request = Request::new(self.objects.data_device, 1).u32(source);
        self.send(request.u32(self.serial));
        // The compositor cancels the old source.
        self.objects.source = source;
        Ok(())
    }

    fn request_clipboard(&mut self) -> io::Result<()> {
        if self.objects.source != 0 || self.objects.data_device == 0 {
            // It comes from this program.
            let _ = self.sender.send(Arrival::Pasted(self.copied.clone()));
            return Ok(());
        }
        let Some(offer) = self.selection else {
            return Ok(());
        };
        let kinds = self.offers.get(&offer).map_or(&[][..], Vec::as_slice);
        let Some(kind) = TEXT_KINDS
            .iter()
            .find(|kind| kinds.iter().any(|other| other == *kind))
        else {
            return Ok(());
        };
        self.receive(offer, kind, Arrival::Pasted)
    }

    fn decoration(&self) -> Decoration {
        Decoration {
            is_needed: !self.is_decorated && self.states & FULL == 0,
            is_maximized: self.states & MAXIMIZED != 0,
        }
    }

    fn obey(&mut self, command: Command) -> io::Result<Vec<Happening>> {
        let mut happenings = Vec::new();
        let toplevel = self.objects.toplevel;
        let request = |code: u16, client: &Client| {
            let request = Request::new(toplevel, code).u32(client.objects.seat);
            request.u32(client.serial)
        };
        match command {
            Command::Move => {
                self.send(request(5, self));
                // The compositor keeps the release of the button for itself.
                self.release_buttons(&mut happenings);
            }
            Command::Menu => {
                let margin = self.margin();
                let [x, y] = self.position.unwrap_or_default().map(|x| x.round() as i32);
                let margin = margin.round() as i32;
                self.send(request(4, self).i32(x + margin).i32(y + margin));
                self.release_buttons(&mut happenings);
            }
            Command::Minimize => self.send(Request::new(toplevel, 13)),
            Command::Maximize => {
                let is_maximized = self.states & MAXIMIZED != 0;
                self.send(Request::new(toplevel, if is_maximized { 10 } else { 9 }));
            }
        }
        Ok(happenings)
    }
}

/// Names for text, the best one first.
const TEXT_KINDS: [&str; 3] = ["text/plain;charset=utf-8", "UTF8_STRING", "text/plain"];

/// The kind of data that file managers offer.
const FILES: &str = "text/uri-list";

/// Paths of the files in a list of addresses.
fn dropped_paths(text: &str) -> Vec<PathBuf> {
    let path = |line: &str| {
        let address = line.trim().strip_prefix("file://")?;
        // The name of the computer comes first, if it is given.
        let mut bytes = address[address.find('/')?..].bytes();
        let mut path = Vec::new();
        while let Some(byte) = bytes.next() {
            path.push(match byte {
                b'%' => {
                    let mut digit = || char::from(bytes.next()?).to_digit(16);
                    (16 * digit()? + digit()?) as u8
                }
                _ => byte,
            });
        }
        Some(PathBuf::from(OsString::from_vec(path)))
    };
    text.lines().filter_map(path).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn addresses_of_files_are_understood() {
        let text = "# files\r\nfile:///tmp/a%20%C3%A4.step\r\nfile://host/b.stl\r\nhttp://c/d\r\n";
        let expected = ["/tmp/a ä.step", "/b.stl"].map(PathBuf::from);
        assert_eq!(dropped_paths(text), expected);
        assert!(dropped_paths("file:///a%2").is_empty());
    }

    /// A compositor for one maximized window, which returns the bytes that it shows last.
    fn compose(socket: &UnixStream) -> Vec<u8> {
        const KEYMAP: &str = "xkb_keymap { xkb_keycodes { <AC01> = 38; };
            xkb_symbols { key <AC01> { [ adiaeresis ] }; }; };";
        const GLOBALS: [&str; 4] = ["wl_compositor", "wl_shm", "xdg_wm_base", "wl_seat"];
        let send = |event: Request| (&*socket).write_all(&event.finish()).unwrap();
        // Numbers of the objects in the order of the list, and of others by their names
        let mut ids: HashMap<&str, u32> = HashMap::new();
        let mut files = VecDeque::new();
        let mut data = Vec::new();
        let mut shown = Vec::new();
        loop {
            let mut bytes = vec![0; 4096];
            let (count, new) = sockets::receive(socket, &mut bytes).unwrap();
            if count == 0 {
                return shown;
            }
            files.extend(new.into_iter().map(File::from));
            data.extend(&bytes[..count]);
            while data.len() >= 8 && data.len() >= (u32_at(&data, 4) >> 16) as usize {
                let rest = data.split_off((u32_at(&data, 4) >> 16) as usize);
                let request = std::mem::replace(&mut data, rest);
                let (object, code) = (u32_at(&request, 0), u32_at(&request, 4) & 0xffff);
                let mut values = Values(&request[8..]);
                let name = ids.iter().find(|(_, id)| **id == object);
                let name = name.map_or("display", |(name, _)| *name);
                let created = match (name, code) {
                    ("display", 0) => {
                        let barrier = values.u32();
                        send(Request::new(barrier, 0).u32(0));
                        send(Request::new(1, 1).u32(barrier));
                        continue;
                    }
                    ("display", 1) => "registry",
                    ("registry", _) => {
                        let global = GLOBALS[values.u32() as usize - 1];
                        assert_eq!(global, values.text());
                        values.u32();
                        global
                    }
                    ("wl_seat", _) => "keyboard",
                    ("wl_compositor", 0) => "surface",
                    ("wl_shm", _) => "pool",
                    ("pool", 0) => "buffer",
                    ("xdg_wm_base", _) => "shell surface",
                    ("shell surface", 1) => "toplevel",
                    ("surface", 3) => "frame",
                    ("surface", 6) => {
                        let Some(frame) = ids.get("frame") else {
                            let event = Request::new(ids["toplevel"], 0).i32(3).i32(2);
                            send(event.u32(4).u32(1));
                            send(Request::new(ids["shell surface"], 0).u32(5));
                            continue;
                        };
                        shown = vec![0; 24];
                        let file: &File = files.back().unwrap();
                        file.read_exact_at(&mut shown, 0).unwrap();
                        send(Request::new(*frame, 0).u32(0));
                        send(Request::new(1, 1).u32(*frame));
                        send(Request::new(ids["buffer"], 0));
                        // The keyboard is unplugged and returns.
                        for capabilities in [0, 2] {
                            send(Request::new(ids["wl_seat"], 0).u32(capabilities));
                        }
                        continue;
                    }
                    _ => continue,
                };
                let id = values.u32();
                ids.insert(created, id);
                match created {
                    "registry" => {
                        for (name, number) in GLOBALS.into_iter().zip(1..) {
                            send(Request::new(id, 0).u32(number).text(name).u32(4));
                        }
                    }
                    "wl_seat" => send(Request::new(id, 0).u32(2)),
                    "keyboard" => {
                        let file = shared_file(KEYMAP.len()).unwrap();
                        file.write_all_at(KEYMAP.as_bytes(), 0).unwrap();
                        let event = Request::new(id, 0).u32(1).u32(KEYMAP.len() as u32);
                        sockets::send(socket, &event.finish(), file.as_fd()).unwrap();
                        if !shown.is_empty() {
                            let event = Request::new(id, 3).u32(9).u32(0);
                            send(event.u32(30).u32(1));
                        }
                    }
                    _ => (),
                }
            }
        }
    }

    #[test]
    fn a_compositor_shows_images_and_reports_keys() {
        let (socket, other) = UnixStream::pair().unwrap();
        let compositor = std::thread::spawn(move || compose(&other));
        let mut window = Client::start(socket, "Test", [10, 20]).unwrap();
        assert_eq!(window.size(), [3, 2]);
        assert!(window.decoration().is_maximized);
        let mut image = Image {
            width: 3,
            height: 2,
            pixels: (0..6).map(|i| [i, 2, 3]).collect(),
        };
        for color in [[7; 3], [9, 8, 7]] {
            image.pixels[4] = color;
            window.show(&image).unwrap();
            let mut happenings = Vec::new();
            while !happenings.contains(&Happening::Input(Event::Text("ä".to_owned()))) {
                happenings.extend(window.wait(Duration::from_secs(5)).unwrap());
            }
            assert!(!window.is_drawing());
        }
        window.socket.shutdown(std::net::Shutdown::Both).unwrap();
        let expected = image.pixels.iter().flat_map(|&[r, g, b]| [b, g, r, 255]);
        assert_eq!(compositor.join().unwrap(), expected.collect::<Vec<u8>>());
    }
}
