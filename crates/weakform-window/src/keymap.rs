//! Descriptions of keyboards in the text format of the X keyboard extension, which
//! Wayland uses.

use std::collections::HashMap;

use weakform_ui::{Event, Modifiers};

use crate::keyboard::{self, LEVEL3, NUM_LOCK, Typist, character, symbol_named};

const LOCK: u16 = 2;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Token<'a> {
    /// A word or number, also a name in angle brackets, which are kept.
    Word(&'a str),
    Text(&'a str),
    Sign(char),
}

fn tokens(text: &str) -> Vec<Token<'_>> {
    let mut tokens = Vec::new();
    let mut rest = text.trim_start();
    while let Some(first) = rest.chars().next() {
        let is_word = |c: char| c.is_alphanumeric() || c == '_';
        let (token, length) = match first {
            '/' if rest.starts_with("//") => (None, rest.find('\n').unwrap_or(rest.len())),
            '#' => (None, rest.find('\n').unwrap_or(rest.len())),
            '"' => {
                let end = rest[1..].find('"').unwrap_or(rest.len() - 1);
                let after = (end + 2).min(rest.len());
                (Some(Token::Text(&rest[1..=end])), after)
            }
            '<' => {
                let end = rest.find('>').map_or(rest.len(), |end| end + 1);
                (Some(Token::Word(&rest[..end])), end)
            }
            _ if is_word(first) => {
                let end = rest.find(|c| !is_word(c)).unwrap_or(rest.len());
                (Some(Token::Word(&rest[..end])), end)
            }
            _ => (Some(Token::Sign(first)), first.len_utf8()),
        };
        tokens.extend(token);
        rest = rest[length..].trim_start();
    }
    tokens
}

/// Splits at a sign that is not inside of brackets.
fn split<'a, 'b>(tokens: &'b [Token<'a>], sign: char) -> Vec<&'b [Token<'a>]> {
    let mut depth = 0;
    let parts = tokens.split(|token| {
        match token {
            Token::Sign('{' | '[' | '(') => depth += 1,
            Token::Sign('}' | ']' | ')') => depth -= 1,
            _ => (),
        }
        depth == 0 && *token == Token::Sign(sign)
    });
    parts.filter(|part| !part.is_empty()).collect()
}

/// What stands between the first bracket and the last one.
fn inside<'a, 'b>(tokens: &'b [Token<'a>], [open, close]: [char; 2]) -> &'b [Token<'a>] {
    let start = tokens.iter().position(|t| *t == Token::Sign(open));
    let end = tokens.iter().rposition(|t| *t == Token::Sign(close));
    match (start, end) {
        (Some(start), Some(end)) if start < end => &tokens[start + 1..end],
        _ => &[],
    }
}

fn word<'a>(tokens: &[Token<'a>], index: usize) -> &'a str {
    match tokens.get(index) {
        Some(Token::Word(word) | Token::Text(word)) => word,
        _ => "",
    }
}

/// How modifiers choose one of the symbols of a key.
#[derive(Clone, Debug, Default)]
struct Type {
    modifiers: u16,
    /// The number of the symbol for some combinations. All others give the first one.
    levels: Vec<(u16, usize)>,
}

#[derive(Clone, Debug, Default)]
struct Key {
    /// Names of the types of each layout, where they are given.
    types: Vec<Option<String>>,
    /// Symbols of each layout.
    groups: Vec<Vec<u32>>,
}

/// What the keys of a keyboard mean.
#[derive(Clone, Debug, Default)]
pub struct Keymap {
    types: HashMap<String, Type>,
    keys: HashMap<u32, Key>,
    level3: u16,
    typist: Typist,
}

/// Which modifiers are held and which layout is used.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct State {
    pub modifiers: u16,
    pub group: usize,
}

impl State {
    pub fn modifiers(&self) -> Modifiers {
        keyboard::modifiers(self.modifiers)
    }
}

fn real_modifier(name: &str) -> u16 {
    const NAMES: [&str; 8] = [
        "Shift", "Lock", "Control", "Mod1", "Mod2", "Mod3", "Mod4", "Mod5",
    ];
    NAMES
        .iter()
        .position(|other| other.eq_ignore_ascii_case(name))
        .map_or(0, |index| 1 << index)
}

/// The type of a key that names none.
fn usual_type(symbols: &[u32]) -> &'static str {
    let is_small = |index: usize| {
        let letter = symbols.get(index).copied().and_then(character);
        letter.is_some_and(char::is_lowercase)
    };
    let is_capital = |index: usize| {
        let letter = symbols.get(index).copied().and_then(character);
        letter.is_some_and(char::is_uppercase)
    };
    let is_pad = symbols
        .iter()
        .take(2)
        .any(|symbol| (0xff80..=0xffbd).contains(symbol));
    let is_letter = is_small(0) && is_capital(1);
    match symbols.len() {
        0 | 1 => "ONE_LEVEL",
        2 if is_letter => "ALPHABETIC",
        2 if is_pad => "KEYPAD",
        2 => "TWO_LEVEL",
        _ if is_letter && is_small(2) && is_capital(3) => "FOUR_LEVEL_ALPHABETIC",
        _ if is_letter => "FOUR_LEVEL_SEMIALPHABETIC",
        _ if is_pad => "FOUR_LEVEL_KEYPAD",
        _ => "FOUR_LEVEL",
    }
}

fn read_symbols(list: &[Token]) -> Vec<u32> {
    let parts = split(list, ',').into_iter();
    // Several symbols at once stand in braces, of which one has to be enough.
    let first = parts.map(|part| part.iter().find(|token| matches!(token, Token::Word(_))));
    first
        .map(|token| match token {
            Some(Token::Word(name)) => symbol_named(name),
            _ => 0,
        })
        .collect()
}

fn read_key(body: &[Token]) -> Key {
    let mut key = Key::default();
    let mut group = 0;
    for part in split(body, ',') {
        let index = |tokens: &[Token]| -> usize {
            let digits = word(tokens, 2).trim_start_matches(|c: char| !c.is_ascii_digit());
            digits.parse().map_or(1, |number: usize| number.max(1)) - 1
        };
        let value = part.iter().position(|token| *token == Token::Sign('='));
        let value = &part[value.map_or(0, |place| place + 1)..];
        let is_list = part[0] == Token::Sign('[');
        if is_list || word(part, 0) == "symbols" {
            let place = if is_list { group } else { index(part) };
            group = place + 1;
            // Layouts that are not possible would need much memory.
            if place < 32 {
                key.groups.resize(key.groups.len().max(group), Vec::new());
                key.groups[place] = read_symbols(inside(value, ['[', ']']));
            }
        } else if word(part, 0) == "type" {
            let name = Some(word(value, 0).to_owned());
            if part.get(1) == Some(&Token::Sign('[')) {
                let place = index(part).min(31);
                key.types.resize(key.types.len().max(place + 1), None);
                key.types[place] = name;
            } else {
                // One type for all layouts
                key.types = vec![name; 32];
            }
        }
    }
    key
}

impl Keymap {
    /// Reads the text of a keymap. What cannot be understood has no effect.
    pub fn read(text: &str) -> Self {
        let tokens = tokens(text.trim_end_matches('\0'));
        let sections = split(inside(&tokens, ['{', '}']), ';');
        let section = |name: &str| {
            let found = sections.iter().find(|section| word(section, 0) == name);
            split(
                found.map_or(&[][..], |section| inside(section, ['{', '}'])),
                ';',
            )
        };
        let mut codes: HashMap<&str, u32> = HashMap::new();
        for line in section("xkb_keycodes") {
            if word(line, 0) == "alias" {
                if let Some(&code) = codes.get(word(line, 3)) {
                    codes.insert(word(line, 1), code);
                }
            } else if let Ok(code) = word(line, 2).parse() {
                codes.insert(word(line, 0), code);
            }
        }
        let mut keymap = Keymap::default();
        // Bits of modifiers that only have a name.
        let mut named: HashMap<&str, u16> = HashMap::new();
        for line in section("xkb_symbols") {
            match word(line, 0) {
                "key" => {
                    if let Some(&code) = codes.get(word(line, 1)) {
                        let key = read_key(inside(line, ['{', '}']));
                        keymap.keys.insert(code, key);
                    }
                }
                "modifier_map" => {
                    let modifier = real_modifier(word(line, 1));
                    for token in inside(line, ['{', '}']) {
                        let Token::Word(name) = token else { continue };
                        let key = codes.get(name).and_then(|code| keymap.keys.get(code));
                        let symbols = match key {
                            Some(key) => key.groups.concat(),
                            None => vec![symbol_named(name)],
                        };
                        for symbol in symbols {
                            let name = match symbol {
                                NUM_LOCK => "NumLock",
                                LEVEL3 | 0xfe04 | 0xfe05 => "LevelThree",
                                0xfe11..=0xfe13 => "LevelFive",
                                0xffe7 | 0xffe8 => "Meta",
                                0xffe9 | 0xffea => "Alt",
                                0xffeb | 0xffec => "Super",
                                0xffed | 0xffee => "Hyper",
                                _ => continue,
                            };
                            *named.entry(name).or_default() |= modifier;
                        }
                    }
                }
                _ => (),
            }
        }
        keymap.level3 = named.get("LevelThree").copied().unwrap_or(0);
        // The bits of a combination, unless one of its modifiers cannot be reached.
        let combination = |tokens: &[Token]| -> Option<u16> {
            let words = tokens.iter().filter_map(|token| match token {
                Token::Word(name) if !name.eq_ignore_ascii_case("none") => Some(*name),
                _ => None,
            });
            let mut bits = 0;
            for name in words {
                let bit = real_modifier(name) | named.get(name).copied().unwrap_or(0);
                if bit == 0 {
                    return None;
                }
                bits |= bit;
            }
            Some(bits)
        };
        for line in section("xkb_types") {
            if word(line, 0) != "type" {
                continue;
            }
            let mut result = Type::default();
            for entry in split(inside(line, ['{', '}']), ';') {
                let place = entry.iter().position(|token| *token == Token::Sign('='));
                let Some(place) = place else { continue };
                let value = &entry[place + 1..];
                match word(entry, 0) {
                    "modifiers" => {
                        let parts = split(value, '+').into_iter();
                        let bits = parts.filter_map(combination);
                        result.modifiers = bits.fold(0, |all, bit| all | bit);
                    }
                    "map" => {
                        let level = word(value, 0).trim_start_matches(char::is_alphabetic);
                        let bits = combination(inside(&entry[..place], ['[', ']']));
                        if let (Some(bits), Ok(level)) = (bits, level.parse::<usize>()) {
                            result.levels.push((bits, level.max(1) - 1));
                        }
                    }
                    _ => (),
                }
            }
            keymap.types.insert(word(line, 1).to_owned(), result);
        }
        keymap
    }

    fn symbol(&self, code: u32, state: State) -> u32 {
        let Some(key) = self.keys.get(&code).filter(|key| !key.groups.is_empty()) else {
            return 0;
        };
        // Keys with fewer layouts begin again.
        let group = state.group % key.groups.len();
        let symbols = &key.groups[group];
        let name = key.types.get(group).and_then(Option::as_deref);
        let kind = self.types.get(name.unwrap_or_else(|| usual_type(symbols)));
        let mut level = 0;
        let mut used = 0;
        if let Some(kind) = kind {
            let held = state.modifiers & kind.modifiers;
            let entry = kind.levels.iter().find(|(bits, _)| *bits == held);
            level = entry.map_or(0, |(_, level)| *level);
            used = kind.modifiers;
        }
        let symbol = symbols.get(level).copied().unwrap_or(0);
        if state.modifiers & LOCK & !used != 0 {
            keyboard::capital(symbol)
        } else {
            symbol
        }
    }

    /// What a key does that is pressed.
    pub fn press(&mut self, code: u32, state: State) -> Option<Event> {
        let symbol = self.symbol(code, state);
        let is_third = state.modifiers & self.level3 != 0;
        self.typist.press(symbol, state.modifiers(), is_third)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::keyboard::{CONTROL, SHIFT};

    #[test]
    fn a_keymap_with_two_layouts_is_read() {
        let text = r#"
            xkb_keymap {
            xkb_keycodes "x" {
                minimum = 8; <AE07> = 16; <AD03> = 26; <NMLK> = 77; <KP7> = 79; <LVL3> = 92;
                <DEAD> = 49; alias <LatE> = <AD03>; indicator 1 = "Caps Lock";
            };
            xkb_types "x" {
                virtual_modifiers NumLock,Alt,LevelThree;
                type "ALPHABETIC" { modifiers= Shift+Lock; map[Shift]= Level2;
                    map[Lock]= Level2; level_name[Level1]= "Base"; };
                type "KEYPAD" { modifiers= Shift+NumLock; map[Shift]= Level2;
                    map[NumLock]= Level2; };
                type "TWO_LEVEL" { modifiers= Shift; map[Shift]= Level2; };
                type "FOUR_LEVEL" { modifiers= Shift+LevelThree; map[Shift]= Level2;
                    map[LevelThree]= Level3; map[Shift+LevelThree]= Level4; };
                type "FOUR_LEVEL_SEMIALPHABETIC" { modifiers= Shift+Lock+LevelThree;
                    map[Shift]= Level2; map[Lock]= Level2; map[LevelThree]= Level3;
                    map[Lock+LevelThree]= Level3; preserve[Lock+LevelThree]= Lock; };
            };
            xkb_compatibility "x" { interpret Any+AnyOf(all) { action= NoAction(); }; };
            xkb_symbols "x" { // Two layouts
                name[Group1]="German";
                key <AE07> { [ 7, slash, braceleft, seveneighths ], [ 7, ampersand ] };
                key <AD03> { type= "FOUR_LEVEL_SEMIALPHABETIC",
                    symbols[Group1]= [ e, E, EuroSign, NoSymbol ],
                    symbols[Group2]= [ Cyrillic_u, Cyrillic_U ] };
                key <DEAD> { [ dead_circumflex, degree ] };
                key <NMLK> { [ Num_Lock ] };
                key <KP7> { [ KP_Home, KP_7 ] };
                key <LVL3> { repeat= No, [ ISO_Level3_Shift ] };
                modifier_map Mod2 { <NMLK> };
                modifier_map Mod5 { <LVL3> };
            }; };"#;
        let mut keymap = Keymap::read(text);
        let mut press = |code: u32, modifiers: u16, group: usize| {
            let event = keymap.press(code, State { modifiers, group });
            match event {
                Some(Event::Text(text)) => text,
                Some(Event::Key(key, _)) => format!("{key:?}"),
                _ => String::new(),
            }
        };
        assert_eq!(press(16, 0, 0), "7");
        assert_eq!(press(16, SHIFT, 0), "/");
        assert_eq!(press(16, SHIFT, 1), "&");
        assert_eq!(press(16, 0x80, 0), "{");
        assert_eq!(press(26, LOCK, 0), "E");
        assert_eq!(press(26, 0x80 | LOCK, 0), "€");
        assert_eq!(press(26, SHIFT, 1), "У");
        assert_eq!(press(26, CONTROL, 0), "Letter('e')");
        assert_eq!(press(49, 0, 0), "^");
        assert_eq!(press(79, 0, 0), "Home");
        assert_eq!(press(79, 0x10, 0), "7");
        // A text that ends early or makes no sense does no harm.
        for end in (0..text.len()).step_by(7) {
            Keymap::read(&text[..end]);
        }
    }
}
