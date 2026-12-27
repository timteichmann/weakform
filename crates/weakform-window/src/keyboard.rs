//! What the keys of a keyboard mean in the X Window System.

use weakform_ui::{Event, Key, Modifiers};

use crate::symbols::{named, numbered};

pub const SHIFT: u16 = 1;
const LOCK: u16 = 2;
pub const CONTROL: u16 = 4;

/// The symbol of a key that reaches a third level, such as AltGr.
pub const LEVEL3: u32 = 0xfe03;
pub const NUM_LOCK: u32 = 0xff7f;

/// The number of the symbol for a character.
fn symbol_of(character: char) -> u32 {
    match u32::from(character) {
        code @ (0x20..=0x7e | 0xa0..=0xff) => code,
        code => code + 0x0100_0000,
    }
}

/// The number of a symbol that is given by its name.
pub fn symbol_named(name: &str) -> u32 {
    const OTHERS: [(&str, u32); 63] = [
        ("BackSpace", 0xff08),
        ("Tab", 0xff09),
        ("ISO_Left_Tab", 0xfe20),
        ("Return", 0xff0d),
        ("Escape", 0xff1b),
        ("Delete", 0xffff),
        ("Home", 0xff50),
        ("Left", 0xff51),
        ("Up", 0xff52),
        ("Right", 0xff53),
        ("Down", 0xff54),
        ("Prior", 0xff55),
        ("Page_Up", 0xff55),
        ("Next", 0xff56),
        ("Page_Down", 0xff56),
        ("End", 0xff57),
        ("KP_Enter", 0xff8d),
        ("KP_Home", 0xff95),
        ("KP_Left", 0xff96),
        ("KP_Up", 0xff97),
        ("KP_Right", 0xff98),
        ("KP_Down", 0xff99),
        ("KP_Prior", 0xff9a),
        ("KP_Page_Up", 0xff9a),
        ("KP_Next", 0xff9b),
        ("KP_Page_Down", 0xff9b),
        ("KP_End", 0xff9c),
        ("KP_Insert", 0xff9e),
        ("KP_Delete", 0xff9f),
        ("KP_Multiply", 0xffaa),
        ("KP_Add", 0xffab),
        ("KP_Separator", 0xffac),
        ("KP_Subtract", 0xffad),
        ("KP_Decimal", 0xffae),
        ("KP_Divide", 0xffaf),
        ("KP_Equal", 0xffbd),
        ("Num_Lock", NUM_LOCK),
        ("ISO_Level3_Shift", LEVEL3),
        ("ISO_Level3_Latch", 0xfe04),
        ("ISO_Level3_Lock", 0xfe05),
        ("ISO_Level5_Shift", 0xfe11),
        ("ISO_Level5_Latch", 0xfe12),
        ("ISO_Level5_Lock", 0xfe13),
        ("Shift_L", 0xffe1),
        ("Shift_R", 0xffe2),
        ("Control_L", 0xffe3),
        ("Control_R", 0xffe4),
        ("Caps_Lock", 0xffe5),
        ("Meta_L", 0xffe7),
        ("Meta_R", 0xffe8),
        ("Alt_L", 0xffe9),
        ("Alt_R", 0xffea),
        ("Super_L", 0xffeb),
        ("Super_R", 0xffec),
        ("Hyper_L", 0xffed),
        ("Hyper_R", 0xffee),
        ("dead_grave", 0xfe50),
        ("dead_acute", 0xfe51),
        ("dead_circumflex", 0xfe52),
        ("dead_tilde", 0xfe53),
        ("dead_perispomeni", 0xfe53),
        ("dead_diaeresis", 0xfe57),
        ("Scroll_Lock", 0xff14),
    ];
    let mut letters = name.chars();
    if let (Some(letter), None) = (letters.next(), letters.next()) {
        return u32::from(letter);
    }
    if let Some(character) = named(name) {
        return symbol_of(character);
    }
    if let Some((_, code)) = OTHERS.iter().find(|(other, _)| *other == name) {
        return *code;
    }
    let number = |prefix: &str, base: u32| {
        let digits = name.strip_prefix(prefix)?;
        u32::from_str_radix(digits, base).ok()
    };
    // The keys F1 to F35 and the numbers of the pad follow each other.
    if let Some(index) = number("F", 10).filter(|index| (1..=35).contains(index)) {
        return 0xffbd + index;
    }
    if let Some(digit) = number("KP_", 10).filter(|digit| *digit < 10) {
        return 0xffb0 + digit;
    }
    match number("U", 16) {
        Some(code) => char::from_u32(code).map_or(0, symbol_of),
        None => number("0x", 16).unwrap_or(0),
    }
}

/// The symbols of all keys.
#[derive(Clone, Debug, Default)]
pub struct Keyboard {
    first: u8,
    /// Number of symbols for each key.
    columns: usize,
    symbols: Vec<u32>,
    /// Bits of the state that stand for certain keys.
    level3: u16,
    num_lock: u16,
    typist: Typist,
}

/// Characters of dead keys. Formulas need them alone, not as accents.
fn dead(symbol: u32) -> Option<char> {
    Some(match symbol {
        0xfe50 => '`',
        0xfe51 => '´',
        0xfe52 => '^',
        0xfe53 => '~',
        0xfe57 => '¨',
        _ => return None,
    })
}

pub fn character(symbol: u32) -> Option<char> {
    match symbol {
        0x20..=0x7e | 0xa0..=0xff => char::from_u32(symbol),
        0x0100_0100..=0x0110_ffff => char::from_u32(symbol - 0x0100_0000),
        // The number pad
        0xffb0..=0xffb9 => char::from_u32(symbol - 0xffb0 + u32::from('0')),
        0xffaa => Some('*'),
        0xffab => Some('+'),
        0xffad => Some('-'),
        0xffaf => Some('/'),
        // Numbers have a point, also where the keyboard shows a comma.
        0xffac | 0xffae => Some('.'),
        _ => dead(symbol).or_else(|| numbered(symbol)),
    }
}

/// The symbol with a capital letter instead of a small one.
pub fn capital(symbol: u32) -> u32 {
    let Some(letter) = character(symbol).filter(|letter| letter.is_lowercase()) else {
        return symbol;
    };
    let mut upper = letter.to_uppercase();
    match (upper.next(), upper.next()) {
        (Some(capital), None) => symbol_of(capital),
        _ => symbol,
    }
}

/// Turns symbols into events.
#[derive(Clone, Debug, Default)]
pub struct Typist {
    /// Whether the last key was a dead one, after which a space only completes it.
    is_dead: bool,
}

impl Typist {
    /// What a key does that is pressed. `is_third` tells whether a key like AltGr is held.
    pub fn press(&mut self, symbol: u32, modifiers: Modifiers, is_third: bool) -> Option<Event> {
        if let Some(key) = key(symbol) {
            self.is_dead = false;
            return Some(Event::Key(key, modifiers));
        }
        let character = character(symbol)?;
        // AltGr may set the bit of Ctrl as well.
        if modifiers.control && !is_third {
            let letter = character.to_ascii_lowercase();
            return Some(Event::Key(Key::Letter(letter), modifiers));
        }
        let was_dead = std::mem::replace(&mut self.is_dead, dead(symbol).is_some());
        if was_dead && character == ' ' {
            return None;
        }
        Some(Event::Text(character.to_string()))
    }
}

fn key(symbol: u32) -> Option<Key> {
    Some(match symbol {
        0xff08 => Key::Backspace,
        0xff09 | 0xfe20 => Key::Tab,
        0xff0d | 0xff8d => Key::Enter,
        0xff1b => Key::Escape,
        0xffff | 0xff9f => Key::Delete,
        0xff50 | 0xff95 => Key::Home,
        0xff51 | 0xff96 => Key::Left,
        0xff52 | 0xff97 => Key::Up,
        0xff53 | 0xff98 => Key::Right,
        0xff54 | 0xff99 => Key::Down,
        0xff55 | 0xff9a => Key::PageUp,
        0xff56 | 0xff9b => Key::PageDown,
        0xff57 | 0xff9c => Key::End,
        0xffbe..=0xffc9 => Key::Function((symbol - 0xffbe) as u8 + 1),
        _ => return None,
    })
}

impl Keyboard {
    /// `symbols` has `columns` values for each key from `first` on, and `modifiers` lists
    /// the same number of keys for each of the eight bits of the state.
    pub fn new(first: u8, columns: usize, symbols: Vec<u32>, modifiers: &[u8]) -> Self {
        let mut keyboard = Keyboard {
            first,
            columns,
            symbols,
            ..Default::default()
        };
        let count = (modifiers.len() / 8).max(1);
        for (bit, keys) in modifiers.chunks(count).enumerate() {
            for &code in keys.iter().filter(|code| **code != 0) {
                let row = keyboard.row(code);
                let [level3, num_lock] = [LEVEL3, NUM_LOCK].map(|symbol| row.contains(&symbol));
                keyboard.level3 |= u16::from(level3) << bit;
                keyboard.num_lock |= u16::from(num_lock) << bit;
            }
        }
        keyboard
    }

    fn row(&self, code: u8) -> &[u32] {
        let start = usize::from(code.saturating_sub(self.first)) * self.columns;
        self.symbols
            .get(start..start + self.columns)
            .unwrap_or_default()
    }

    fn symbol(&self, code: u8, state: u16) -> u32 {
        let row = self.row(code);
        let at = |column: usize| row.get(column).copied().unwrap_or(0);
        let is_shifted = state & SHIFT != 0;
        // The second group belongs to another layout.
        let group = if state & 0x2000 != 0 && at(2) != 0 {
            2
        } else {
            0
        };
        if state & self.level3 != 0 && at(4) != 0 {
            let symbol = at(4 + usize::from(is_shifted));
            return if symbol == 0 { at(4) } else { symbol };
        }
        let [plain, shifted] = [at(group), at(group + 1)];
        let is_pad = (0xff80..=0xffb9).contains(&shifted);
        let has_numbers = state & self.num_lock != 0;
        let is_shifted = if is_pad && has_numbers {
            !is_shifted
        } else {
            is_shifted
        };
        let symbol = match is_shifted && shifted != 0 {
            true => shifted,
            false => plain,
        };
        // The lock only applies to letters.
        if state & LOCK != 0 {
            capital(symbol)
        } else {
            symbol
        }
    }

    /// What a key does that is pressed.
    pub fn press(&mut self, code: u8, state: u16) -> Option<Event> {
        let symbol = self.symbol(code, state);
        let is_third = state & self.level3 != 0;
        self.typist.press(symbol, modifiers(state), is_third)
    }
}

pub fn modifiers(state: u16) -> Modifiers {
    Modifiers {
        shift: state & SHIFT != 0,
        control: state & CONTROL != 0,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn keys_of_a_german_keyboard() {
        // Three keys: 8 with brackets, a with æ, and the dead circumflex; then AltGr,
        // the lock of the number pad and the 4 on it.
        let rows: [[u32; 6]; 6] = [
            [0x38, 0x28, 0x38, 0x28, 0x5b, 0x0100_2122],
            [0x61, 0x41, 0x61, 0x41, 0xe6, 0xc6],
            [0xfe52, 0xb0, 0xfe52, 0xb0, 0, 0],
            [LEVEL3, 0, LEVEL3, 0, 0, 0],
            [NUM_LOCK, 0, NUM_LOCK, 0, 0, 0],
            [0xff96, 0xffb4, 0xff96, 0xffb4, 0, 0],
        ];
        let mut modifiers = [0; 8];
        modifiers[4] = 14;
        modifiers[7] = 13;
        let mut keyboard = Keyboard::new(10, 6, rows.concat(), &modifiers);
        let mut text = |code: u8, state: u16| match keyboard.press(code, state) {
            Some(Event::Text(text)) => text,
            Some(Event::Key(key, modifiers)) => format!("{key:?} {}", modifiers.control),
            _ => String::new(),
        };
        assert_eq!(text(10, 0), "8");
        assert_eq!(text(10, SHIFT), "(");
        assert_eq!(text(10, 0x80), "[");
        assert_eq!(text(11, LOCK), "A");
        assert_eq!(text(11, CONTROL), "Letter('a') true");
        assert_eq!(text(12, 0), "^");
        assert_eq!(text(15, 0), "Left false");
        assert_eq!(text(15, 0x10), "4");
    }
}
