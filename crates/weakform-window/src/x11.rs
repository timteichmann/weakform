//! A client of the X Window System, version 11.
//!
//! All numbers are sent with the lowest byte first, which the client may choose.

use std::collections::HashMap;
use std::io::{self, Read, Write};
use std::net::TcpStream;
use std::os::unix::net::UnixStream;
use std::path::PathBuf;
use std::sync::Arc;
use std::sync::mpsc::{Receiver, RecvTimeoutError, Sender, channel};
use std::time::Duration;

use weakform_render::{Color, Image};
use weakform_ui::{Button, Event, Modifiers, Pointer};

use crate::keyboard::{Keyboard, modifiers};
use crate::{Happening, Window};

/// What arrives at the main thread.
enum Arrival {
    /// A reply, an event or an error with all its bytes.
    Packet(Vec<u8>),
    Wake,
    Lost(io::Error),
}

// Atoms that every server knows.
const ATOM: u32 = 4;
const CARDINAL: u32 = 6;
const RESOURCE_MANAGER: u32 = 23;
const STRING: u32 = 31;
const WM_CLASS: u32 = 67;
const WM_NAME: u32 = 39;

/// Atoms that the server has to be asked for.
struct Atoms {
    protocols: u32,
    delete: u32,
    name: u32,
    utf8: u32,
    clipboard: u32,
    targets: u32,
    /// The property where the content of the clipboard is left.
    transfer: u32,
    process: u32,
}

/// How the server wants its pixels.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Format {
    depth: u8,
    /// Bytes per pixel.
    bytes: usize,
    /// Rows are filled up to a multiple of this number of bytes.
    padding: usize,
    has_low_byte_first: bool,
    /// Bits of red, green and blue.
    masks: [u32; 3],
}

impl Format {
    fn pixel(&self, color: Color) -> u32 {
        let mut pixel = 0;
        for (mask, part) in self.masks.into_iter().zip(color) {
            // Colors may have more or fewer than eight bits.
            let largest = u64::from(mask >> mask.trailing_zeros().min(31));
            let value = (u64::from(part) * largest + 127) / 255;
            pixel |= (value as u32) << mask.trailing_zeros().min(31);
        }
        pixel
    }

    fn row(&self, colors: &[Color], bytes: &mut Vec<u8>) {
        let start = bytes.len();
        let is_usual = self.masks == [0xff_0000, 0xff00, 0xff];
        if is_usual && self.bytes == 4 && self.has_low_byte_first {
            bytes.extend(colors.iter().flat_map(|&[r, g, b]| [b, g, r, 0]));
        } else {
            for &color in colors {
                let pixel = self.pixel(color);
                if self.has_low_byte_first {
                    bytes.extend(&pixel.to_le_bytes()[..self.bytes]);
                } else {
                    bytes.extend(&pixel.to_be_bytes()[4 - self.bytes..]);
                }
            }
        }
        let length = (bytes.len() - start).next_multiple_of(self.padding);
        bytes.resize(start + length, 0);
    }
}

/// What the server tells about itself.
struct Setup {
    first_id: u32,
    /// The largest size of a request in bytes.
    longest: usize,
    first_key: u8,
    last_key: u8,
    root: u32,
    format: Format,
}

pub struct Client {
    out: Box<dyn Write + Send>,
    arrivals: Receiver<Arrival>,
    sender: Sender<Arrival>,
    /// Packets that came while waiting for a reply.
    waiting: Vec<Vec<u8>>,
    /// Number of requests that were sent, whose lowest bits the server repeats.
    count: u16,
    setup: Setup,
    atoms: Atoms,
    window: u32,
    context: u32,
    cursors: HashMap<u32, u32>,
    cursor: Option<u32>,
    next_id: u32,
    keyboard: Keyboard,
    modifiers: Modifiers,
    size: [usize; 2],
    scale: f64,
    /// What the window shows.
    shown: Option<Image>,
    /// The request whose reply says that the last image has been drawn.
    drawing: Option<u16>,
    /// The text that other programs can paste.
    copied: String,
    last_time: u32,
}

fn u16_at(bytes: &[u8], at: usize) -> u16 {
    bytes
        .get(at..at + 2)
        .map_or(0, |part| u16::from_le_bytes([part[0], part[1]]))
}

fn i16_at(bytes: &[u8], at: usize) -> i16 {
    u16_at(bytes, at).cast_signed()
}

fn u32_at(bytes: &[u8], at: usize) -> u32 {
    bytes.get(at..at + 4).map_or(0, |part| {
        u32::from_le_bytes([part[0], part[1], part[2], part[3]])
    })
}

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

/// A request without its length, which is filled in when it is sent.
struct Request(Vec<u8>);

impl Request {
    fn new(code: u8, detail: u8) -> Self {
        Request(vec![code, detail, 0, 0])
    }

    fn u8(mut self, value: u8) -> Self {
        self.0.push(value);
        self
    }

    fn u16(mut self, value: u16) -> Self {
        self.0.extend(value.to_le_bytes());
        self
    }

    fn u32(mut self, value: u32) -> Self {
        self.0.extend(value.to_le_bytes());
        self
    }

    fn bytes(mut self, bytes: &[u8]) -> Self {
        self.0.extend(bytes);
        self
    }

    fn finish(mut self) -> Vec<u8> {
        self.0.resize(self.0.len().next_multiple_of(4), 0);
        let length = (self.0.len() / 4) as u16;
        self.0[2..4].copy_from_slice(&length.to_le_bytes());
        self.0
    }
}

/// Where a display is: the host if there is one, and its number.
fn read_display(text: &str) -> Option<(&str, u16)> {
    let (host, rest) = text.rsplit_once(':')?;
    let number = rest.split('.').next()?.parse().ok()?;
    let host = if host == "unix" { "" } else { host };
    Some((host, number))
}

/// A secret that proves that the user may use a display, from the content of a file.
fn read_secret(file: &[u8], display: u16, host: &str) -> Option<Vec<u8>> {
    const NAME: &[u8] = b"MIT-MAGIC-COOKIE-1";
    const LOCAL: u16 = 256;
    let mut rest = file;
    let mut take = || -> Option<Option<(u16, [Vec<u8>; 4])>> {
        if rest.is_empty() {
            return None;
        }
        let mut read = |count: usize| {
            let (part, after) = rest.split_at_checked(count)?;
            rest = after;
            Some(part.to_vec())
        };
        // Unlike in the protocol, the highest byte comes first.
        let mut entry = || {
            let family = read(2)?;
            let mut parts = [const { Vec::new() }; 4];
            for part in &mut parts {
                let length = read(2)?;
                *part = read(usize::from(u16::from_be_bytes([length[0], length[1]])))?;
            }
            Some((u16::from_be_bytes([family[0], family[1]]), parts))
        };
        Some(entry())
    };
    let mut fallback = None;
    while let Some(Some((family, [address, number, name, data]))) = take() {
        let is_display = number.is_empty() || number == display.to_string().as_bytes();
        if !is_display || name != NAME {
            continue;
        }
        if family == LOCAL && address == host.as_bytes() {
            return Some(data);
        }
        fallback.get_or_insert(data);
    }
    fallback
}

type Stream = (Box<dyn Read + Send>, Box<dyn Write + Send>);

fn connect(host: &str, number: u16) -> io::Result<Stream> {
    if !host.is_empty() && !host.starts_with('/') {
        let stream = TcpStream::connect((host, 6000 + number))?;
        stream.set_nodelay(true)?;
        return Ok((Box::new(stream.try_clone()?), Box::new(stream)));
    }
    let path = format!("/tmp/.X11-unix/X{number}");
    let stream = UnixStream::connect(&path).or_else(|error| {
        #[cfg(target_os = "linux")]
        {
            use std::os::linux::net::SocketAddrExt;
            let address = std::os::unix::net::SocketAddr::from_abstract_name(&path)?;
            UnixStream::connect_addr(&address).map_err(|_| error)
        }
        #[cfg(not(target_os = "linux"))]
        Err(error)
    })?;
    Ok((Box::new(stream.try_clone()?), Box::new(stream)))
}

fn read_setup(bytes: &[u8]) -> Option<Setup> {
    let vendor = usize::from(u16_at(bytes, 16));
    let formats = 32 + vendor.next_multiple_of(4);
    let format_count = usize::from(*bytes.get(21)?);
    let screen = formats + 8 * format_count;
    let visual = u32_at(bytes, screen + 32);
    let depth = *bytes.get(screen + 38)?;
    let format = (0..format_count)
        .map(|index| formats + 8 * index)
        .find(|&at| bytes.get(at) == Some(&depth))?;
    let mut at = screen + 40;
    let mut masks = None;
    for _ in 0..*bytes.get(screen + 39)? {
        let count = usize::from(u16_at(bytes, at + 2));
        for entry in (0..count).map(|index| at + 8 + 24 * index) {
            if u32_at(bytes, entry) == visual {
                masks = Some([8, 12, 16].map(|offset| u32_at(bytes, entry + offset)));
            }
        }
        at += 8 + 24 * count;
    }
    Some(Setup {
        first_id: u32_at(bytes, 4),
        longest: 4 * usize::from(u16_at(bytes, 18)),
        first_key: *bytes.get(26)?,
        last_key: *bytes.get(27)?,
        root: u32_at(bytes, screen),
        format: Format {
            depth,
            bytes: usize::from(*bytes.get(format + 1)?) / 8,
            padding: (usize::from(*bytes.get(format + 2)?) / 8).max(1),
            has_low_byte_first: *bytes.get(22)? == 0,
            masks: masks.filter(|masks| !masks.contains(&0))?,
        },
    })
}

/// Introduces the program to the server.
fn greet((input, out): &mut Stream, secret: Option<Vec<u8>>) -> io::Result<Setup> {
    let name: &[u8] = if secret.is_some() {
        b"MIT-MAGIC-COOKIE-1"
    } else {
        b""
    };
    let secret = secret.unwrap_or_default();
    let mut greeting = vec![b'l', 0, 11, 0, 0, 0];
    greeting.extend((name.len() as u16).to_le_bytes());
    greeting.extend((secret.len() as u16).to_le_bytes());
    greeting.extend([0, 0]);
    for part in [name, &secret] {
        greeting.extend(part);
        greeting.resize(greeting.len().next_multiple_of(4), 0);
    }
    out.write_all(&greeting)?;
    let mut head = [0; 8];
    input.read_exact(&mut head)?;
    let mut body = vec![0; 4 * usize::from(u16_at(&head, 6))];
    input.read_exact(&mut body)?;
    if head[0] != 1 {
        let reason = &body[..usize::from(head[1]).min(body.len())];
        let reason = String::from_utf8_lossy(reason).trim().to_owned();
        return Err(io::Error::new(
            io::ErrorKind::PermissionDenied,
            format!("Display connection refused: {reason}"),
        ));
    }
    read_setup(&body).ok_or_else(|| invalid("Display color format not supported"))
}

/// Reads packets until the connection ends.
fn listen(mut input: Box<dyn Read + Send>, sender: &Sender<Arrival>) {
    const REPLY: u8 = 1;
    const GENERIC: u8 = 35;
    loop {
        let mut packet = vec![0; 32];
        let mut result = input.read_exact(&mut packet);
        if result.is_ok() && [REPLY, GENERIC].contains(&(packet[0] & 0x7f)) {
            packet.resize(32 + 4 * u32_at(&packet, 4) as usize, 0);
            result = input.read_exact(&mut packet[32..]);
        }
        let arrival = match result {
            Ok(()) => Arrival::Packet(packet),
            Err(error) => Arrival::Lost(error),
        };
        let is_lost = matches!(arrival, Arrival::Lost(_));
        if sender.send(arrival).is_err() || is_lost {
            return;
        }
    }
}

impl Client {
    /// Opens a window on the display that the environment names. The size is independent
    /// of the resolution.
    pub fn open(title: &str, size: [usize; 2]) -> io::Result<Self> {
        let display = std::env::var("DISPLAY")
            .map_err(|_| io::Error::new(io::ErrorKind::NotFound, "No display: DISPLAY not set"))?;
        let (host, number) =
            read_display(&display).ok_or_else(|| invalid(format!("Invalid DISPLAY: {display}")))?;
        let stream = connect(host, number).map_err(|error| {
            io::Error::new(error.kind(), format!("Display connection failed: {error}"))
        })?;
        let file = std::env::var_os("XAUTHORITY").map(PathBuf::from);
        let file = file.or_else(|| Some(std::env::home_dir()?.join(".Xauthority")));
        let file = file.and_then(|file| std::fs::read(file).ok());
        let name = std::fs::read_to_string("/proc/sys/kernel/hostname").unwrap_or_default();
        let secret = file.and_then(|file| read_secret(&file, number, name.trim()));
        Client::start(stream, secret, title, size)
    }

    fn start(
        mut stream: Stream,
        secret: Option<Vec<u8>>,
        title: &str,
        size: [usize; 2],
    ) -> io::Result<Self> {
        let setup = greet(&mut stream, secret)?;
        let (input, out) = stream;
        let (sender, arrivals) = channel();
        let copy = sender.clone();
        std::thread::spawn(move || listen(input, &copy));
        let mut window = Client {
            out,
            arrivals,
            sender,
            waiting: Vec::new(),
            count: 0,
            atoms: Atoms {
                protocols: 0,
                delete: 0,
                name: 0,
                utf8: 0,
                clipboard: 0,
                targets: 0,
                transfer: 0,
                process: 0,
            },
            window: setup.first_id,
            context: setup.first_id + 1,
            cursors: HashMap::new(),
            cursor: None,
            next_id: setup.first_id + 2,
            keyboard: Keyboard::default(),
            modifiers: Modifiers::default(),
            size,
            scale: 1.0,
            shown: None,
            drawing: None,
            copied: String::new(),
            last_time: 0,
            setup,
        };
        window.atoms = Atoms {
            protocols: window.atom("WM_PROTOCOLS")?,
            delete: window.atom("WM_DELETE_WINDOW")?,
            name: window.atom("_NET_WM_NAME")?,
            utf8: window.atom("UTF8_STRING")?,
            clipboard: window.atom("CLIPBOARD")?,
            targets: window.atom("TARGETS")?,
            transfer: window.atom("WEAKFORM_TRANSFER")?,
            process: window.atom("_NET_WM_PID")?,
        };
        window.scale = window.read_scale()?;
        window.size = size.map(|size| (size as f64 * window.scale).round() as usize);
        window.read_keyboard()?;
        window.create(title)?;
        Ok(window)
    }

    fn create(&mut self, title: &str) -> io::Result<()> {
        const KEEP_TOP_LEFT: u32 = 1;
        // Keys, buttons, motion, exposure and changes of the size
        const EVENTS: u32 = 0x1 | 0x4 | 0x8 | 0x40 | 0x8000 | 0x2_0000;
        let [width, height] = self.size.map(|size| size as u16);
        let id = self.window;
        let request = Request::new(1, 0).u32(id).u32(self.setup.root);
        let request = request.u16(0).u16(0).u16(width).u16(height).u16(0).u16(1);
        let request = request.u32(0).u32(0x10 | 0x800);
        self.send(request.u32(KEEP_TOP_LEFT).u32(EVENTS))?;
        self.send(Request::new(55, 0).u32(self.context).u32(id).u32(0))?;
        self.set_title(title)?;
        self.set_property(id, WM_CLASS, STRING, b"weakform\0Weakform\0")?;
        let delete = self.atoms.delete.to_le_bytes();
        self.set_property(id, self.atoms.protocols, ATOM, &delete)?;
        let process = std::process::id().to_le_bytes();
        self.set_property(id, self.atoms.process, CARDINAL, &process)?;
        self.send(Request::new(8, 0).u32(id))?;
        self.out.flush()
    }

    fn send(&mut self, request: Request) -> io::Result<u16> {
        self.out.write_all(&request.finish())?;
        self.count = self.count.wrapping_add(1);
        Ok(self.count)
    }

    /// Sends a request and waits for its reply.
    fn ask(&mut self, request: Request) -> io::Result<Vec<u8>> {
        const PATIENCE: Duration = Duration::from_secs(10);
        let number = self.send(request)?;
        loop {
            let packet = match self.arrivals.recv_timeout(PATIENCE) {
                Ok(Arrival::Packet(packet)) => packet,
                Ok(Arrival::Wake) => continue,
                Ok(Arrival::Lost(error)) => return Err(error),
                Err(_) => return Err(invalid("Display not responding")),
            };
            match packet[0] {
                1 if u16_at(&packet, 2) == number => return Ok(packet),
                0 if u16_at(&packet, 2) == number => {
                    return Err(invalid(format!("Display error {}", packet[1])));
                }
                _ => self.waiting.push(packet),
            }
        }
    }

    fn atom(&mut self, name: &str) -> io::Result<u32> {
        let request = Request::new(16, 0).u16(name.len() as u16).u16(0);
        let reply = self.ask(request.bytes(name.as_bytes()))?;
        Ok(u32_at(&reply, 8))
    }

    fn set_property(&mut self, window: u32, name: u32, kind: u32, data: &[u8]) -> io::Result<()> {
        let bits = if [ATOM, CARDINAL].contains(&kind) {
            32
        } else {
            8
        };
        let count = data.len() as u32 * 8 / u32::from(bits);
        let request = Request::new(18, 0).u32(window).u32(name).u32(kind);
        let request = request.u8(bits).bytes(&[0; 3]).u32(count).bytes(data);
        self.send(request).map(|_| ())
    }

    /// The type and the content of a property, which is deleted if requested.
    fn property(&mut self, window: u32, name: u32, is_deleted: bool) -> io::Result<(u32, Vec<u8>)> {
        const MOST_WORDS: u32 = 0x40_0000;
        let request = Request::new(20, u8::from(is_deleted)).u32(window).u32(name);
        let reply = self.ask(request.u32(0).u32(0).u32(MOST_WORDS))?;
        let length = u32_at(&reply, 16) as usize * usize::from(reply[1]) / 8;
        let data = reply.get(32..32 + length).unwrap_or_default().to_vec();
        Ok((u32_at(&reply, 8), data))
    }

    /// The resolution that the desktop asks programs to assume.
    fn read_scale(&mut self) -> io::Result<f64> {
        const USUAL: f64 = 96.0;
        let (_, text) = self.property(self.setup.root, RESOURCE_MANAGER, false)?;
        let text = String::from_utf8_lossy(&text).into_owned();
        let entry = text.lines().find_map(|line| line.strip_prefix("Xft.dpi:"));
        let resolution = entry.and_then(|value| value.trim().parse::<f64>().ok());
        Ok((resolution.unwrap_or(USUAL) / USUAL).clamp(0.5, 4.0))
    }

    fn read_keyboard(&mut self) -> io::Result<()> {
        let first = self.setup.first_key;
        let count = self.setup.last_key - first + 1;
        let request = Request::new(101, 0).u8(first).u8(count).u16(0);
        let reply = self.ask(request)?;
        let symbols = reply[32..].chunks(4).map(|part| u32_at(part, 0)).collect();
        let modifiers = self.ask(Request::new(119, 0))?;
        let columns = usize::from(reply[1]);
        self.keyboard = Keyboard::new(first, columns, symbols, &modifiers[32..]);
        Ok(())
    }

    fn arrive(&mut self, arrival: Arrival, happenings: &mut Vec<Happening>) -> io::Result<()> {
        match arrival {
            Arrival::Packet(packet) => self.handle(&packet, happenings),
            Arrival::Wake => {
                happenings.push(Happening::Other);
                Ok(())
            }
            Arrival::Lost(error) => Err(error),
        }
    }

    fn handle(&mut self, packet: &[u8], happenings: &mut Vec<Happening>) -> io::Result<()> {
        let mut input = |event: Event| happenings.push(Happening::Input(event));
        let kind = packet[0] & 0x7f;
        if (2..=6).contains(&kind) {
            self.last_time = u32_at(packet, 4);
            let position = [24, 26].map(|at| f64::from(i16_at(packet, at)) / self.scale);
            let state = u16_at(packet, 28);
            let held = modifiers(state);
            if held != self.modifiers {
                self.modifiers = held;
                input(Event::Modifiers(held));
            }
            if kind >= 4 {
                input(Event::Moved(position));
            }
            match kind {
                2 => {
                    if let Some(event) = self.keyboard.press(packet[1], state) {
                        input(event);
                    }
                }
                4 | 5 => {
                    let button = match packet[1] {
                        1 => Some(Button::Left),
                        2 => Some(Button::Middle),
                        3 => Some(Button::Right),
                        _ => None,
                    };
                    match (button, packet[1]) {
                        (Some(button), _) if kind == 4 => input(Event::Pressed(button)),
                        (Some(button), _) => input(Event::Released(button)),
                        (None, 4) if kind == 4 => input(Event::Scrolled(1.0)),
                        (None, 5) if kind == 4 => input(Event::Scrolled(-1.0)),
                        _ => (),
                    }
                }
                _ => (),
            }
            return Ok(());
        }
        match kind {
            // The reply to the question after an image
            1 | 0 if self.drawing == Some(u16_at(packet, 2)) => {
                self.drawing = None;
                happenings.push(Happening::Other);
            }
            // Parts of the window were covered.
            12 => {
                self.shown = None;
                happenings.push(Happening::Other);
            }
            22 => {
                let size = [20, 22].map(|at| usize::from(u16_at(packet, at)));
                if size != self.size {
                    self.size = size;
                    happenings.push(Happening::Other);
                }
            }
            30 => self.answer(packet)?,
            31 if u32_at(packet, 20) != 0 => {
                let (kind, data) = self.property(self.window, self.atoms.transfer, true)?;
                if kind == self.atoms.utf8 || kind == STRING {
                    let text = String::from_utf8_lossy(&data).into_owned();
                    happenings.push(Happening::Input(Event::Pasted(text)));
                }
            }
            33 if u32_at(packet, 8) == self.atoms.protocols
                && u32_at(packet, 12) == self.atoms.delete =>
            {
                happenings.push(Happening::Closing);
            }
            34 => self.read_keyboard()?,
            _ => (),
        }
        Ok(())
    }

    /// Hands the copied text to another program.
    fn answer(&mut self, packet: &[u8]) -> io::Result<()> {
        let [time, _, requestor, selection, target, property] =
            [4, 8, 12, 16, 20, 24].map(|at| u32_at(packet, at));
        // Old programs name no property.
        let mut property = if property == 0 { target } else { property };
        if target == self.atoms.targets {
            let known = [self.atoms.targets, self.atoms.utf8].map(u32::to_le_bytes);
            self.set_property(requestor, property, ATOM, &known.concat())?;
        } else if target == self.atoms.utf8 && self.copied.len() + 32 < self.setup.longest {
            let text = std::mem::take(&mut self.copied);
            self.set_property(requestor, property, target, text.as_bytes())?;
            self.copied = text;
        } else {
            property = 0;
        }
        let notice = Request::new(25, 0).u32(requestor).u32(0);
        let notice = notice.u8(31).u8(0).u16(0).u32(time).u32(requestor);
        let notice = notice.u32(selection).u32(target).u32(property);
        self.send(notice.bytes(&[0; 8]))?;
        self.out.flush()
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
        self.size
    }

    fn scale(&self) -> f64 {
        self.scale
    }

    fn is_drawing(&self) -> bool {
        self.drawing.is_some()
    }

    fn set_title(&mut self, title: &str) -> io::Result<()> {
        // Old window managers only know the first one.
        let plain: Vec<u8> = title
            .chars()
            .map(|c| u8::try_from(u32::from(c)).unwrap_or(b'-'))
            .collect();
        self.set_property(self.window, WM_NAME, STRING, &plain)?;
        let (name, utf8) = (self.atoms.name, self.atoms.utf8);
        self.set_property(self.window, name, utf8, title.as_bytes())?;
        self.out.flush()
    }

    fn set_pointer(&mut self, pointer: Pointer) -> io::Result<()> {
        // Numbers in the font with the cursors that every server has
        let shape = match pointer {
            Pointer::Arrow => 68,
            Pointer::Text => 152,
            Pointer::Hand => 60,
            Pointer::Horizontal => 108,
            Pointer::Vertical => 116,
        };
        if self.cursor == Some(shape) {
            return Ok(());
        }
        self.cursor = Some(shape);
        let cursor = match self.cursors.get(&shape) {
            Some(cursor) => *cursor,
            None => {
                let (font, cursor) = (self.next_id, self.next_id + 1);
                self.next_id += 2;
                self.send(Request::new(45, 0).u32(font).u16(6).u16(0).bytes(b"cursor"))?;
                let request = Request::new(94, 0).u32(cursor).u32(font).u32(font);
                let request = request.u16(shape as u16).u16(shape as u16 + 1);
                let black = request.u16(0).u16(0).u16(0);
                self.send(black.u16(u16::MAX).u16(u16::MAX).u16(u16::MAX))?;
                self.send(Request::new(46, 0).u32(font))?;
                self.cursors.insert(shape, cursor);
                cursor
            }
        };
        self.send(Request::new(2, 0).u32(self.window).u32(0x4000).u32(cursor))?;
        self.out.flush()
    }

    fn show(&mut self, image: &Image) -> io::Result<()> {
        const HEAD: usize = 24;
        let width = image.width;
        let old = self.shown.take();
        let old = old.filter(|old| (old.width, old.height) == (width, image.height));
        let is_same = |row: usize| {
            let range = row * width..(row + 1) * width;
            old.as_ref()
                .is_some_and(|old| old.pixels[range.clone()] == image.pixels[range])
        };
        let mut data = Vec::new();
        self.setup.format.row(&vec![[0; 3]; width], &mut data);
        let most = ((self.setup.longest - HEAD) / data.len().max(1)).max(1);
        let mut row = 0;
        let mut has_changed = false;
        while row < image.height {
            if is_same(row) {
                row += 1;
                continue;
            }
            let end = (row..image.height.min(row + most))
                .find(|&row| is_same(row))
                .unwrap_or(image.height.min(row + most));
            data.clear();
            for line in image.pixels[row * width..end * width].chunks(width) {
                self.setup.format.row(line, &mut data);
            }
            let request = Request::new(72, 2).u32(self.window).u32(self.context);
            let request = request.u16(width as u16).u16((end - row) as u16);
            let request = request.u16(0).u16(row as u16);
            let request = request.u8(0).u8(self.setup.format.depth).u16(0);
            self.send(request.bytes(&data))?;
            has_changed = true;
            row = end;
        }
        self.shown = Some(image.clone());
        if has_changed {
            // The reply to any question comes after the image was drawn.
            self.drawing = Some(self.send(Request::new(43, 0))?);
        }
        self.out.flush()
    }

    fn copy(&mut self, text: String) -> io::Result<()> {
        self.copied = text;
        let request = Request::new(22, 0)
            .u32(self.window)
            .u32(self.atoms.clipboard);
        self.send(request.u32(self.last_time))?;
        self.out.flush()
    }

    fn request_clipboard(&mut self) -> io::Result<()> {
        let atoms = &self.atoms;
        let request = Request::new(24, 0).u32(self.window).u32(atoms.clipboard);
        let request = request.u32(atoms.utf8).u32(atoms.transfer);
        self.send(request.u32(self.last_time))?;
        self.out.flush()
    }

    fn wait(&mut self, patience: Duration) -> io::Result<Vec<Happening>> {
        let mut happenings = Vec::new();
        if self.waiting.is_empty() {
            match self.arrivals.recv_timeout(patience) {
                Ok(arrival) => self.arrive(arrival, &mut happenings)?,
                Err(RecvTimeoutError::Timeout) => return Ok(happenings),
                Err(RecvTimeoutError::Disconnected) => {
                    return Err(invalid("Display connection lost"));
                }
            }
        }
        loop {
            // Handling a packet may make others wait.
            for packet in std::mem::take(&mut self.waiting) {
                self.handle(&packet, &mut happenings)?;
            }
            match self.arrivals.try_recv() {
                Ok(arrival) => self.arrive(arrival, &mut happenings)?,
                Err(_) if self.waiting.is_empty() => return Ok(happenings),
                Err(_) => (),
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_display_shows_images_and_reports_keys() {
        const FIRST_ID: u32 = 0x20_0000;
        let (client, server) = UnixStream::pair().unwrap();
        // It is as long as the largest request that this display takes.
        let mut setup = vec![0_u8; 32];
        setup[4..8].copy_from_slice(&FIRST_ID.to_le_bytes());
        setup[16] = 3;
        setup[18] = 100;
        (setup[20], setup[21]) = (1, 1);
        (setup[26], setup[27]) = (8, 9);
        setup.extend(b"abc\0");
        setup.extend([24, 32, 32, 0, 0, 0, 0, 0]);
        let mut screen = vec![0_u8; 40];
        (screen[0], screen[32], screen[38], screen[39]) = (7, 0x21, 24, 1);
        setup.extend(screen);
        setup.extend([24, 0, 1, 0, 0, 0, 0, 0]);
        setup.extend([0x21, 0, 0, 0, 4, 8, 0, 1]);
        setup.extend(
            [0xff_0000_u32, 0xff00, 0xff, 0]
                .map(u32::to_le_bytes)
                .concat(),
        );

        let display = std::thread::spawn(move || {
            let mut stream = server;
            let mut read = |count: usize| {
                let mut bytes = vec![0; count];
                stream.read_exact(&mut bytes).ok().map(|()| bytes)
            };
            let greeting = read(12).unwrap();
            assert_eq!(greeting[..4], [b'l', 0, 11, 0]);
            assert_eq!((greeting[6], greeting[8]), (18, 5));
            assert_eq!(read(28).unwrap()[..18], *b"MIT-MAGIC-COOKIE-1");
            let mut out = stream.try_clone().unwrap();
            let words = (setup.len() / 4) as u8;
            out.write_all(&[1, 0, 11, 0, 0, 0, words, 0]).unwrap();
            out.write_all(&setup).unwrap();
            let mut read = |count: usize| {
                let mut bytes = vec![0; count];
                stream.read_exact(&mut bytes).ok().map(|()| bytes)
            };
            let mut screen = vec![0; 4 * 10 * 20];
            let mut count = 0_u16;
            while let Some(head) = read(4) {
                let body = read(4 * usize::from(u16_at(&head, 2)) - 4).unwrap();
                assert!(body.len() <= 396);
                count += 1;
                let mut reply = vec![1, 0];
                reply.extend(count.to_le_bytes());
                reply.resize(32, 0);
                match head[0] {
                    16 => reply[8] = count as u8 + 100,
                    // The resolution, and symbols of two keys
                    20 => {
                        reply[1] = 8;
                        reply.extend(b"Xft.dpi:\t96\n");
                        (reply[4], reply[8], reply[16]) = (3, 31, 12);
                    }
                    101 => {
                        (reply[1], reply[4]) = (2, 4);
                        reply.extend([0x61, 0x41, 0x62, 0x42].map(u32::to_le_bytes).concat());
                    }
                    119 => {
                        (reply[1], reply[4]) = (1, 2);
                        reply.extend([0; 8]);
                    }
                    43 => (),
                    72 => {
                        let [width, height] = [8, 10].map(|at| u16_at(&body, at) as usize);
                        assert_eq!((width, body[17]), (10, 24));
                        let start = 40 * u16_at(&body, 14) as usize;
                        let data = &body[20..];
                        assert_eq!(data.len(), 40 * height);
                        screen[start..start + data.len()].copy_from_slice(data);
                        continue;
                    }
                    _ => continue,
                }
                out.write_all(&reply).unwrap();
                if head[0] == 43 {
                    // The second key with Shift
                    let mut event = vec![2, 9];
                    event.resize(32, 0);
                    event[28] = 1;
                    out.write_all(&event).unwrap();
                }
            }
            screen
        });

        let line = client.try_clone().unwrap();
        let stream: Stream = (Box::new(client.try_clone().unwrap()), Box::new(client));
        let secret = Some(vec![1, 2, 3, 4, 5]);
        let mut window = Client::start(stream, secret, "Test", [10, 20]).unwrap();
        let mut image = Image {
            width: 10,
            height: 20,
            pixels: (0..200).map(|i| [i as u8, 2, 3]).collect(),
        };
        window.show(&image).unwrap();
        image.pixels[57] = [9, 8, 7];
        window.show(&image).unwrap();
        let mut happenings = Vec::new();
        // One for each image, so that the display is not cut off in the middle of an answer
        let key = Happening::Input(Event::Text("B".to_owned()));
        while happenings.iter().filter(|other| **other == key).count() < 2 {
            happenings.extend(window.wait(Duration::from_secs(5)).unwrap());
        }
        line.shutdown(std::net::Shutdown::Both).unwrap();
        let expected = image.pixels.iter().flat_map(|&[r, g, b]| [b, g, r, 0]);
        assert_eq!(display.join().unwrap(), expected.collect::<Vec<u8>>());
    }

    #[test]
    fn the_secret_of_a_display_is_found() {
        let entry = |family: u16, parts: [&[u8]; 4]| {
            let mut bytes = family.to_be_bytes().to_vec();
            for part in parts {
                bytes.extend((part.len() as u16).to_be_bytes());
                bytes.extend(part);
            }
            bytes
        };
        let name = b"MIT-MAGIC-COOKIE-1";
        let file = [
            entry(256, [b"other", b"1", name, b"first"]),
            entry(65535, [b"", b"", name, b"any"]),
            entry(256, [b"here", b"0", name, b"mine"]),
        ];
        assert_eq!(read_secret(&file.concat(), 0, "here").unwrap(), b"mine");
        assert_eq!(read_secret(&file.concat(), 2, "here").unwrap(), b"any");
        assert_eq!(read_display("host:10.0"), Some(("host", 10)));
        assert_eq!(read_display(":1"), Some(("", 1)));
    }
}
