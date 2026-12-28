//! What the user does.

use std::path::PathBuf;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Button {
    Left,
    Middle,
    Right,
}

/// Keys that do not write a character, and letters together with Ctrl or Command.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Key {
    Left,
    Right,
    Up,
    Down,
    Home,
    End,
    PageUp,
    PageDown,
    Backspace,
    Delete,
    Enter,
    Tab,
    Escape,
    Function(u8),
    Letter(char),
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Modifiers {
    pub shift: bool,
    /// Ctrl, or Command on a Mac.
    pub control: bool,
}

/// Something that a window reports. Positions are independent of the resolution.
#[derive(Clone, Debug, PartialEq)]
pub enum Event {
    Moved([f64; 2]),
    Pressed(Button),
    Released(Button),
    /// Turns of the wheel, positive to see what is above.
    Scrolled(f64),
    Key(Key, Modifiers),
    Text(String),
    /// The content of the clipboard after a request for it.
    Pasted(String),
    /// A file that was dragged onto the window.
    Dropped(PathBuf),
    Modifiers(Modifiers),
}

/// What the interface has to draw because the desktop does not.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Decoration {
    /// Whether it needs buttons for the window and a place where it can be moved.
    pub is_needed: bool,
    pub is_maximized: bool,
}

/// What the user wants to do with the window.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Command {
    /// The pointer moves it as long as the button is held.
    Move,
    /// Show the menu of the desktop for windows.
    Menu,
    Minimize,
    /// Fill the screen, or return to the old size.
    Maximize,
}

/// The state of all devices with what changed since the last frame.
#[derive(Clone, Debug, Default)]
pub struct Input {
    pub pointer: [f64; 2],
    /// How far the pointer moved.
    pub moved: [f64; 2],
    /// How far it moved since a button was pressed.
    pub travelled: f64,
    pub is_down: [bool; 3],
    pub pressed: [bool; 3],
    pub released: [bool; 3],
    /// Whether the left button was pressed twice quickly at one place.
    pub is_double: bool,
    pub scrolled: f64,
    pub modifiers: Modifiers,
    /// Keys and text in the order in which they came.
    pub typed: Vec<Event>,
    last_press: Option<(std::time::Instant, [f64; 2])>,
}

impl Input {
    pub fn add(&mut self, event: Event) {
        match event {
            Event::Moved(position) => {
                for (moved, (new, old)) in
                    self.moved.iter_mut().zip(position.iter().zip(self.pointer))
                {
                    *moved += new - old;
                }
                let distance = [0, 1].map(|i| position[i] - self.pointer[i]);
                self.travelled += distance[0].hypot(distance[1]);
                self.pointer = position;
            }
            Event::Pressed(button) => {
                self.is_down[button as usize] = true;
                self.pressed[button as usize] = true;
                self.travelled = 0.0;
                // What came before does not belong to a movement with this button.
                self.moved = [0.0; 2];
                if button == Button::Left {
                    const QUICK: u128 = 400;
                    let is_near = |place: [f64; 2]| {
                        (place[0] - self.pointer[0]).hypot(place[1] - self.pointer[1]) < 4.0
                    };
                    let last = self.last_press.take();
                    self.is_double = last.is_some_and(|(time, place)| {
                        time.elapsed().as_millis() < QUICK && is_near(place)
                    });
                    if !self.is_double {
                        self.last_press = Some((std::time::Instant::now(), self.pointer));
                    }
                }
            }
            Event::Released(button) => {
                self.is_down[button as usize] = false;
                self.released[button as usize] = true;
            }
            Event::Scrolled(turns) => self.scrolled += turns,
            Event::Modifiers(modifiers) => self.modifiers = modifiers,
            Event::Key(_, modifiers) => {
                self.modifiers = modifiers;
                self.typed.push(event);
            }
            // The application itself takes care of files.
            Event::Dropped(_) => (),
            Event::Text(_) | Event::Pasted(_) => self.typed.push(event),
        }
    }

    /// Whether a button is down since an earlier frame.
    pub fn is_holding(&self) -> bool {
        let mut buttons = self.is_down.iter().zip(&self.pressed);
        buttons.any(|(is_down, is_new)| *is_down && !is_new)
    }

    /// Forgets what changed, when a frame has been drawn.
    pub fn finish(&mut self) {
        self.moved = [0.0; 2];
        self.pressed = [false; 3];
        self.released = [false; 3];
        self.is_double = false;
        self.scrolled = 0.0;
        self.typed.clear();
    }

    /// Takes a key out of what was typed.
    pub fn take_key(&mut self, key: Key, control: bool) -> bool {
        let position = self.typed.iter().position(|event| {
            matches!(event, Event::Key(other, modifiers)
                if *other == key && modifiers.control == control)
        });
        position.map(|index| self.typed.remove(index)).is_some()
    }
}
