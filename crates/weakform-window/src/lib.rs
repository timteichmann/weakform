//! The window of the graphical interface.
//!
//! [`run`] shows a [`weakform_ui::App`]. Each platform has a module that opens a window and
//! translates its events. On Linux and similar systems, they speak the Wayland protocol or
//! the one of the X Window System.

#[cfg(not(all(unix, not(target_os = "macos"), not(target_os = "android"))))]
use std::io;
#[cfg(not(all(unix, not(target_os = "macos"), not(target_os = "android"))))]
use std::path::Path;

#[cfg(target_os = "linux")]
mod border;
#[cfg(all(unix, not(target_os = "macos"), not(target_os = "android")))]
mod keyboard;
#[cfg(target_os = "linux")]
mod keymap;
#[cfg(target_os = "linux")]
mod sockets;
#[cfg(all(unix, not(target_os = "macos"), not(target_os = "android")))]
mod symbols;
#[cfg(target_os = "linux")]
mod wayland;
#[cfg(all(unix, not(target_os = "macos"), not(target_os = "android")))]
mod x11;

#[cfg(all(unix, not(target_os = "macos"), not(target_os = "android")))]
mod window {
    use std::io;
    use std::path::Path;
    use std::sync::Arc;
    use std::time::Duration;

    use weakform_render::Image;
    use weakform_ui::{App, Command, Decoration, Event, Pointer};

    /// Something that a window reports.
    #[derive(Clone, Debug, PartialEq)]
    pub enum Happening {
        Input(Event),
        /// The user wants to close the window.
        Closing,
        /// A new size, a message from another thread or the like, after which the window
        /// has to be drawn.
        Other,
    }

    /// A window on some kind of display.
    pub trait Window {
        /// Lets other threads interrupt [`Window::wait`].
        fn waker(&self) -> Arc<dyn Fn() + Send + Sync>;
        /// Width and height in pixels.
        fn size(&self) -> [usize; 2];
        /// Pixels per unit of the interface.
        fn scale(&self) -> f64;
        /// Whether the last image is not visible yet.
        fn is_drawing(&self) -> bool;
        /// Waits until something happens, but not longer than `patience`.
        fn wait(&mut self, patience: Duration) -> io::Result<Vec<Happening>>;
        /// Shows an image, of which only the rows that changed are sent.
        fn show(&mut self, image: &Image) -> io::Result<()>;
        fn set_title(&mut self, title: &str) -> io::Result<()>;
        fn set_pointer(&mut self, pointer: Pointer) -> io::Result<()>;
        /// Offers text to other programs.
        fn copy(&mut self, text: String) -> io::Result<()>;
        /// Asks for the content of the clipboard, which arrives as an event.
        fn request_clipboard(&mut self) -> io::Result<()>;

        /// What the interface has to draw because the desktop does not.
        fn decoration(&self) -> Decoration {
            Decoration::default()
        }

        /// Moves the window or the like, if the interface has to offer that.
        fn obey(&mut self, _command: Command) -> io::Result<Vec<Happening>> {
            Ok(Vec::new())
        }
    }

    fn open(title: &str, size: [usize; 2]) -> io::Result<Box<dyn Window>> {
        #[cfg(target_os = "linux")]
        match crate::wayland::Client::open(title, size) {
            // Displays that are too old may know the other protocol.
            Some(Err(error)) if error.kind() == io::ErrorKind::Unsupported => (),
            Some(window) => return Ok(Box::new(window?)),
            None => (),
        }
        Ok(Box::new(crate::x11::Client::open(title, size)?))
    }

    /// Opens a window, with a model if a file is given, until the user closes it.
    pub fn run(path: Option<&Path>) -> io::Result<()> {
        let mut window = open("Weakform", [1400, 900])?;
        let wake = window.waker();
        weakform_ui::load_fonts();
        let mut app = App::new(move || wake());
        app.use_settings();
        match path {
            Some(path) => app.open(path),
            None => app.welcome(),
        }
        let mut title = String::new();
        let mut is_outdated = true;
        let mut happenings = Vec::new();
        while !app.has_quit() {
            // While something runs, the time that has passed is shown.
            let patience = match (app.is_waiting(), app.is_busy()) {
                _ if !happenings.is_empty() => Duration::ZERO,
                _ if window.is_drawing() => Duration::from_secs(1),
                _ if is_outdated => Duration::ZERO,
                (true, _) => Duration::from_millis(40),
                (_, true) => Duration::from_millis(500),
                _ => Duration::from_secs(3600),
            };
            happenings.extend(window.wait(patience)?);
            let mut events: Vec<Event> = Vec::new();
            is_outdated |= happenings.is_empty();
            for happening in happenings.drain(..) {
                is_outdated = true;
                match happening {
                    Happening::Input(event) => events.push(event),
                    Happening::Closing => app.quit(),
                    Happening::Other => (),
                }
            }
            // Frames that the display has not shown yet must not pile up.
            if window.is_drawing() && events.is_empty() {
                continue;
            }
            app.set_decoration(window.decoration());
            let image = app.frame(events, window.size(), window.scale());
            is_outdated = window.is_drawing();
            if !is_outdated {
                window.show(image)?;
            }
            if app.title() != title {
                title = app.title();
                window.set_title(&title)?;
            }
            window.set_pointer(app.pointer())?;
            if let Some(text) = app.take_copied() {
                window.copy(text)?;
            }
            if app.wants_clipboard() {
                window.request_clipboard()?;
            }
            if let Some(command) = app.take_command() {
                happenings = window.obey(command)?;
            }
        }
        Ok(())
    }
}

#[cfg(all(unix, not(target_os = "macos"), not(target_os = "android")))]
pub use window::run;
#[cfg(all(unix, not(target_os = "macos"), not(target_os = "android")))]
use window::{Happening, Window};

/// Opens a window, with a model if a file is given, until the user closes it.
#[cfg(not(all(unix, not(target_os = "macos"), not(target_os = "android"))))]
pub fn run(_path: Option<&Path>) -> io::Result<()> {
    Err(io::Error::new(
        io::ErrorKind::Unsupported,
        "Graphical interface not supported on this platform",
    ))
}
