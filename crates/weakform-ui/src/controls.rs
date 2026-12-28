//! Buttons, fields and other parts of the interface.
//!
//! They are drawn anew for each frame. What has to be remembered in between, such as the
//! control that is being dragged, is found by a number that identifies the control.

use std::collections::HashMap;
use std::hash::{DefaultHasher, Hash, Hasher};

use weakform_render::{Color, Face, MARK, text_width};

use crate::catalog::Place as Kind;
use crate::change::split_list;
use crate::completion::{Completion, Names, Outcome, Refers, Way};
use crate::editor::{Clipboard, Editor, Place};
use crate::icons::Icon;
use crate::input::{Event, Input, Key};
use crate::paint::{Paint, Rect};
use crate::references::Target;
use crate::steady::Columns;
use crate::theme::Theme;

/// Height of capital letters of normal text.
pub const TEXT: f64 = 9.5;
/// The same for the text of a model.
const CODE: f64 = 9.0;
/// Height of a row with text.
pub const ROW: f64 = 28.0;
/// Radius of the corners of buttons and fields.
pub const CORNER: f64 = 6.0;
/// Height of a line of a paragraph.
const LINE: f64 = 17.0;

pub type Id = u64;

/// The width of normal text.
pub fn width(text: &str) -> f64 {
    text_width(text, TEXT, Face::Normal)
}

fn code_width(text: &str) -> f64 {
    text_width(text, CODE, Face::Code)
}

/// The number of a control from anything that is different for each one.
pub fn id(source: impl Hash) -> Id {
    let mut hasher = DefaultHasher::new();
    source.hash(&mut hasher);
    hasher.finish()
}

/// What the pointer looks like.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Pointer {
    #[default]
    Arrow,
    Text,
    Hand,
    /// Moves an edge to the left or right.
    Horizontal,
    /// Moves an edge up or down.
    Vertical,
}

/// What controls remember between frames.
#[derive(Default)]
pub struct Memory {
    /// The control on which a button was pressed.
    pub active: Option<Id>,
    /// The control that receives what is typed.
    pub focus: Option<Id>,
    field: Option<(Id, Editor)>,
    offsets: HashMap<Id, [f64; 2]>,
    pub pointer: Pointer,
    /// What a button does, and where it is.
    pub hint: Option<(Rect, String)>,
    pub clipboard: Clipboard,
    /// The field that was drawn last, with its value.
    last_field: Option<(Id, String)>,
    /// Whether the next field that is drawn is edited, after the key Tab.
    is_next_wanted: bool,
    /// The same for the one before, after Shift and Tab.
    is_last_wanted: bool,
    /// A field that was reached with a key and has to become visible.
    reached: Option<Rect>,
    pub completion: Completion,
    choice: Option<Choice>,
    /// What the row of a list below the pointer stands for.
    pub pointed: Option<Target>,
}

/// A field for domains or boundaries that can also be chosen in the picture.
struct Choice {
    id: Id,
    /// Nothing if it takes both.
    place: Option<Kind>,
    /// Its value without what is being typed.
    value: String,
    /// Whether it was drawn since the last frame.
    is_present: bool,
    /// The field that filters the list of places. The choice goes on during its use.
    filter: Option<Id>,
}

/// What a field shows apart from what is typed.
#[derive(Clone, Copy, Debug, Default)]
pub struct Entry<'a> {
    pub value: &'a str,
    /// Shown while there is no value.
    pub placeholder: &'a str,
    /// Before and after the value.
    pub prefix: &'a str,
    pub unit: &'a str,
    pub is_wrong: bool,
    /// The room for the words of the value, if it follows others.
    pub columns: Option<&'a Columns>,
    /// What the value can refer to.
    pub names: Option<Names<'a>>,
}

/// What happened to an area.
#[derive(Clone, Copy, Debug, Default)]
pub struct Response {
    pub is_hovered: bool,
    pub is_held: bool,
    pub is_clicked: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Style {
    Normal,
    /// The most important action.
    Primary,
    /// Without an edge unless the pointer is there.
    Flat,
}

/// The edge of a field with a mistake, or of one that is only empty yet.
fn fault(theme: &Theme, value: &str) -> Color {
    match value.is_empty() {
        true => theme.kinds[1],
        false => theme.error,
    }
}

pub struct Ui<'a> {
    pub paint: &'a mut Paint,
    pub input: &'a mut Input,
    pub memory: &'a mut Memory,
    pub theme: &'static Theme,
    /// Whether controls react, which they do not below an open list.
    pub is_enabled: bool,
}

/// The widths of buttons next to each other, which have the same room besides their names.
pub fn choice_widths(names: &[(&str, usize)], room: f64) -> Vec<f64> {
    let widths = names.iter().map(|(name, _)| width(name));
    let rest = room - widths.clone().sum::<f64>();
    widths.map(|own| own + rest / names.len() as f64).collect()
}

impl Ui<'_> {
    pub fn is_over(&self, area: Rect) -> bool {
        let visible = area.common(&self.paint.clip());
        let cover = self.memory.completion.cover;
        let is_covered = cover.is_some_and(|cover| cover.contains(self.input.pointer));
        self.is_enabled && !is_covered && visible.contains(self.input.pointer)
    }

    /// Lets an area react to the left button.
    pub fn touch(&mut self, id: Id, area: Rect) -> Response {
        if !self.paint.is_silent() {
            let visible = area.common(&self.paint.clip());
            self.paint.controls.push(visible);
        }
        let is_over = self.is_over(area);
        if is_over && self.input.pressed[0] {
            self.memory.active = Some(id);
            if self.memory.focus != Some(id) {
                self.memory.focus = None;
            }
        }
        let is_active = self.memory.active == Some(id);
        Response {
            is_hovered: is_over && (is_active || self.memory.active.is_none()),
            is_held: is_active,
            is_clicked: is_active && is_over && self.input.released[0],
        }
    }

    pub fn label(&mut self, text: &str, left: f64, middle: f64, color: Color) {
        self.paint
            .text(text, [left, middle], TEXT, (color, Face::Normal));
    }

    /// Text that stands out.
    pub fn title(&mut self, text: &str, area: Rect, color: Color) {
        let shown = shortened(text, area.width(), Face::Strong);
        let at = [area.left, area.middle()[1]];
        self.paint.text(&shown, at, TEXT, (color, Face::Strong));
    }

    /// Text that ends with dots where the room does.
    pub fn short_label(&mut self, text: &str, area: Rect, color: Color) {
        let shown = shortened(text, area.width(), Face::Normal);
        self.label(&shown, area.left, area.middle()[1], color);
    }

    /// Text over several lines. Returns the height that it needs.
    pub fn paragraph(&mut self, text: &str, area: Rect, color: Color) -> f64 {
        let mut top = area.top;
        for line in wrapped(text, area.width()) {
            self.label(&line, area.left, top + LINE / 2.0, color);
            top += LINE;
        }
        top - area.top
    }

    fn background(&mut self, area: Rect, style: Style, response: Response) -> Color {
        let theme = self.theme;
        let is_pressed = response.is_held && response.is_hovered;
        match style {
            Style::Primary => {
                let color = match (is_pressed, response.is_hovered) {
                    (true, _) => theme.accent_pressed,
                    (false, true) => theme.accent_hover,
                    _ => theme.accent,
                };
                self.paint.fill_round(area, CORNER, color);
                theme.on_accent
            }
            Style::Normal => {
                let color = match (is_pressed, response.is_hovered) {
                    (true, _) => theme.selected,
                    (false, true) => theme.hover,
                    _ => theme.surface,
                };
                self.paint.frame(area, CORNER, theme.edge, color);
                theme.ink
            }
            Style::Flat => {
                if response.is_hovered {
                    let color = if is_pressed {
                        theme.selected
                    } else {
                        theme.hover
                    };
                    self.paint.fill_round(area, CORNER, color);
                }
                theme.ink
            }
        }
    }

    pub fn button(&mut self, id: Id, area: Rect, text: &str, style: Style) -> bool {
        self.sign_button(id, area, None, text, style)
    }

    /// A button with a sign before its text.
    pub fn sign_button(
        &mut self,
        id: Id,
        area: Rect,
        icon: Option<Icon>,
        text: &str,
        style: Style,
    ) -> bool {
        const SIGN: f64 = 22.0;
        let response = self.touch(id, area);
        let color = self.background(area, style, response);
        let [x, y] = area.middle();
        let sign = if icon.is_some() { SIGN } else { 0.0 };
        let left = x - (width(text) + sign) / 2.0;
        if let Some(icon) = icon {
            let color = if style == Style::Flat {
                self.theme.accent
            } else {
                color
            };
            self.paint
                .icon(icon, [left + SIGN / 2.0 - 3.0, y], 16.0, color);
        }
        self.label(text, left + sign, y, color);
        response.is_clicked
    }

    /// A button with a sign, which is explained when the pointer rests there.
    pub fn tool_button(
        &mut self,
        id: Id,
        area: Rect,
        icon: Icon,
        hint: &str,
        is_possible: bool,
    ) -> bool {
        let theme = self.theme;
        if !is_possible {
            self.icon(
                icon,
                area.middle(),
                crate::theme::between(theme.faint, theme.panel),
            );
            return false;
        }
        let response = self.touch(id, area);
        self.paint.note_text(hint, area.middle());
        self.background(area, Style::Flat, response);
        let color = if response.is_hovered {
            theme.ink
        } else {
            theme.soft
        };
        self.icon(icon, area.middle(), color);
        if response.is_hovered && !hint.is_empty() {
            self.memory.hint = Some((area, hint.to_owned()));
        }
        response.is_clicked
    }

    pub fn icon(&mut self, icon: Icon, middle: [f64; 2], color: Color) {
        self.paint.icon(icon, middle, 18.0, color);
    }

    /// A square that is checked or not, with a label. Returns whether it was clicked.
    pub fn check_box(&mut self, id: Id, area: Rect, label: &str, is_checked: bool) -> bool {
        let response = self.touch(id, area);
        let mut area = area;
        let sign = area.take_left(24.0);
        self.check_mark(sign, is_checked);
        self.short_label(label, area, self.theme.ink);
        response.is_clicked
    }

    /// The sign of something that can be switched on, at the left of an area.
    pub fn check_mark(&mut self, area: Rect, is_checked: bool) {
        let theme = self.theme;
        let mark = Rect::new(area.left, area.middle()[1] - 7.5, 15.0, 15.0);
        if is_checked {
            self.paint.fill_round(mark, 4.0, theme.accent);
            self.paint
                .icon(Icon::Check, mark.middle(), 13.0, theme.on_accent);
        } else {
            let color = self.mark_color(area);
            self.paint.frame(mark, 4.0, color, theme.surface);
        }
    }

    fn mark_color(&self, area: Rect) -> Color {
        match self.is_over(area) {
            true => self.theme.accent,
            false => self.theme.faint,
        }
    }

    /// A button that opens a list. An empty value shows what applies without it. Returns
    /// the place of the list after a click.
    pub fn drop_down(&mut self, id: Id, area: Rect, entry: Entry) -> Option<[f64; 2]> {
        let response = self.touch(id, area);
        let theme = self.theme;
        let color = match (entry.is_wrong, response.is_hovered) {
            (true, _) => fault(theme, entry.value),
            (_, true) => theme.faint,
            _ => theme.edge,
        };
        self.paint.frame(area, CORNER - 1.0, color, theme.surface);
        let arrow = [area.right - 12.0, area.middle()[1]];
        self.paint.icon(Icon::Down, arrow, 15.0, theme.soft);
        let inner = Rect {
            left: area.left + 8.0,
            right: area.right - 22.0,
            ..area
        };
        if entry.value.is_empty() {
            self.short_label(entry.placeholder, inner, theme.faint);
        } else if let Some(columns) = entry.columns {
            self.steady_label(entry.value, columns, inner, (theme.ink, Face::Normal));
        } else {
            self.short_label(entry.value, inner, theme.ink);
        }
        let at = [area.left, area.bottom + 3.0];
        response.is_clicked.then_some(at)
    }

    /// A handle on a line, at a part of its length. Returns the part where it is dragged.
    pub fn slider(&mut self, id: Id, area: Rect, part: f64) -> Option<f64> {
        let track = Rect {
            left: area.left + 8.0,
            right: area.right - 12.0,
            ..area
        };
        let response = self.touch(id, area);
        let new = (self.input.pointer[0] - track.left) / track.width().max(1.0);
        let new = response.is_held.then_some(new.clamp(0.0, 1.0));
        if response.is_hovered || response.is_held {
            self.memory.pointer = Pointer::Hand;
        }
        let [_, y] = track.middle();
        let line = Rect::new(track.left, y - 1.5, track.width(), 3.0);
        self.paint.fill_round(line, 1.5, self.theme.edge);
        let x = track.left + new.unwrap_or(part).clamp(0.0, 1.0) * track.width();
        let handle = Rect::new(x - 7.0, y - 7.0, 14.0, 14.0);
        self.paint.fill_round(handle, 7.0, self.theme.accent);
        new
    }

    /// One of several choices next to each other, each with the number of entries that belong
    /// to the selection. Returns the one that was clicked.
    pub fn choices(
        &mut self,
        id: Id,
        area: Rect,
        names: &[(&str, usize)],
        selected: usize,
    ) -> Option<usize> {
        let theme = self.theme;
        self.paint.fill_round(area, CORNER + 1.0, theme.hover);
        let mut row = area.inset(3.0);
        let parts = choice_widths(names, row.width());
        let mut result = None;
        for (index, (name, count)) in names.iter().enumerate() {
            let place = row.take_left(parts[index]);
            let response = self.touch(crate::controls::id((id, index)), place);
            if response.is_clicked {
                result = Some(index);
            }
            let is_strong = index == selected || response.is_hovered;
            if index == selected {
                self.paint.shadow(place, CORNER - 1.0, 3.0, theme.shadow);
                self.paint.fill_round(place, CORNER - 1.0, theme.raised);
            }
            let color = if is_strong { theme.ink } else { theme.soft };
            let [x, y] = place.middle();
            if *count == 0 {
                self.label(name, x - width(name) / 2.0, y, color);
                continue;
            }
            // Without room for the number, a dot has to do.
            const GAP: f64 = 5.0;
            let number = count.to_string();
            let has_room = width(name) + GAP + width(&number) + 8.0 < place.width() - 6.0;
            let size = match has_room {
                true => [(width(&number) + 8.0).max(16.0), 16.0],
                false => [5.0; 2],
            };
            let left = x - (width(name) + GAP + size[0]) / 2.0;
            self.label(name, left, y, color);
            let left = left + width(name) + GAP;
            let sign = Rect::new(left, y - size[1] / 2.0, size[0], size[1]);
            self.paint.fill_round(sign, size[1] / 2.0, MARK);
            if has_room {
                let left = sign.middle()[0] - width(&number) / 2.0;
                self.label(&number, left, y, [0xff; 3]);
            }
        }
        result
    }

    /// Explains the button below the pointer, above everything else.
    pub fn show_hint(&mut self) {
        let Some((area, text)) = self.memory.hint.take() else {
            return;
        };
        let theme = self.theme;
        let screen = self.paint.area();
        let size = [width(&text) + 18.0, 26.0];
        let left = area.middle()[0] - size[0] / 2.0;
        let left = left.min(screen.right - size[0] - 6.0).max(6.0);
        let below = area.bottom + 6.0;
        let top = match below + size[1] > screen.bottom {
            true => area.top - 6.0 - size[1],
            false => below,
        };
        let tip = Rect::new(left, top, size[0], size[1]);
        self.paint.shadow(tip, CORNER, 8.0, 1.5 * theme.shadow);
        self.paint.fill_round(tip, CORNER, theme.ink);
        self.label(&text, left + 9.0, tip.middle()[1], theme.surface);
    }

    /// A strip between two areas that can be moved. Returns by how much.
    pub fn divider(&mut self, id: Id, area: Rect, is_upright: bool) -> f64 {
        let response = self.touch(id, area);
        if !response.is_hovered && !response.is_held {
            return 0.0;
        }
        self.memory.pointer = if is_upright {
            Pointer::Horizontal
        } else {
            Pointer::Vertical
        };
        let [x, y] = area.middle();
        let line = if is_upright {
            Rect::new(x - 1.0, area.top, 2.0, area.height())
        } else {
            Rect::new(area.left, y - 1.0, area.width(), 2.0)
        };
        self.paint.fill(line, self.theme.accent);
        match response.is_held {
            true => self.input.moved[usize::from(!is_upright)],
            false => 0.0,
        }
    }

    /// Lets the content of an area move up and down. Returns how far it is moved.
    pub fn scroll(&mut self, id: Id, area: Rect, height: f64) -> f64 {
        const SPEED: f64 = 60.0;
        const WIDTH: f64 = 10.0;
        let largest = (height - area.height()).max(0.0);
        let mut offset = self.memory.offsets.get(&id).map_or(0.0, |o| o[1]);
        if self.is_over(area) {
            offset -= SPEED * self.input.scrolled;
        }
        let is_inside = |field: &mut Rect| area.left <= field.left && field.right <= area.right;
        if let Some(field) = self.memory.reached.take_if(is_inside) {
            offset += (field.bottom + 8.0 - area.bottom).max(0.0);
            offset -= (area.top + 8.0 - field.top).max(0.0);
        }
        if largest > 0.0 {
            let mut bar = area;
            let bar = bar.take_right(WIDTH);
            let length = (bar.height() * area.height() / height).max(24.0);
            let room = bar.height() - length;
            let handle = |offset: f64| {
                let top = bar.top + room * offset / largest;
                Rect::new(bar.left + 2.0, top + 2.0, WIDTH - 4.0, length - 4.0)
            };
            let shown = handle(offset.clamp(0.0, largest));
            let response = self.touch(crate::controls::id((id, "bar")), bar);
            if response.is_held && room > 0.0 {
                offset += self.input.moved[1] * largest / room;
            }
            let color = if response.is_hovered || response.is_held {
                self.theme.faint
            } else {
                crate::theme::between(self.theme.faint, self.theme.panel)
            };
            self.paint.fill_round(shown, 3.0, color);
        }
        let offset = offset.clamp(0.0, largest);
        self.memory.offsets.insert(id, [0.0, offset]);
        offset
    }

    /// Moves the content of an area so that a part of it is visible.
    pub fn show(&mut self, id: Id, area: Rect, [top, bottom]: [f64; 2]) {
        let offset = &mut self.memory.offsets.entry(id).or_default()[1];
        *offset = offset.max(bottom - area.height()).min(top).max(0.0);
    }

    /// Tells for which places a field is, whenever it is drawn.
    pub fn offer_places(&mut self, id: Id, place: Option<Kind>, value: &str) {
        let known = self.memory.choice.take_if(|choice| choice.id == id);
        if self.is_editing(id) || known.is_some() {
            self.memory.choice = Some(Choice {
                id,
                place,
                value: value.to_owned(),
                is_present: true,
                filter: known.and_then(|choice| choice.filter),
            });
        }
    }

    /// The places that the field in use takes. Without a kind, it takes all of them.
    pub fn wanted_place(&self) -> Option<Option<Kind>> {
        self.memory.choice.as_ref().map(|choice| choice.place)
    }

    /// The names in the field for places that is in use.
    pub fn chosen_places(&self) -> Vec<String> {
        let Some(choice) = &self.memory.choice else {
            return Vec::new();
        };
        match &self.memory.field {
            Some((id, editor)) if *id == choice.id => split_list(&editor.text()),
            _ => split_list(&choice.value),
        }
    }

    /// Adds a place to the field in use or removes it.
    pub fn choose_place(&mut self, name: &str) {
        self.return_to_choice();
        if let Some(choice) = &self.memory.choice {
            self.memory.completion.choose(choice.id, name);
        }
    }

    /// Goes on with the field for places.
    pub fn return_to_choice(&mut self) {
        let Some(Choice { id, value, .. }) = &self.memory.choice else {
            return;
        };
        let (id, value) = (*id, value.clone());
        if !self.is_editing(id) {
            self.edit(id, &value);
        }
    }

    /// Gives the focus back to the control that had it before others were pressed, as long
    /// as places are chosen.
    pub fn keep_choosing(&mut self, focus: Option<Id>) {
        if self.memory.choice.is_some() {
            self.memory.focus = focus;
        }
    }

    /// A field for the text that filters a list of places. Returns each new text.
    pub fn filter_field(&mut self, id: Id, area: Rect, entry: Entry) -> Option<String> {
        let value = entry.value;
        let new = self.field(id, area, entry);
        if let Some(choice) = &mut self.memory.choice {
            choice.filter = Some(id);
        }
        let typed = self.memory.field.as_ref().filter(|field| field.0 == id);
        let typed = typed.map(|(_, editor)| editor.text());
        typed.or(new).filter(|text| text != value)
    }

    /// Starts editing a field.
    pub fn edit(&mut self, id: Id, value: &str) {
        self.memory.focus = Some(id);
        self.memory.field = Some((id, Editor::field(value)));
        self.memory.completion.begin();
    }

    /// Whether a field is being edited or begins to be.
    pub fn is_editing(&self, id: Id) -> bool {
        self.memory.focus == Some(id)
    }

    /// Handles what is typed into a field. Returns whether it is complete and whether its
    /// text is a new value, although more can be typed.
    fn type_into(&mut self, id: Id, editor: &mut Editor, names: Option<Names>) -> (bool, bool) {
        let mut has_changed = false;
        let mut finish = |outcome: Outcome| {
            has_changed |= outcome == Outcome::Changed;
            outcome == Outcome::Complete
        };
        let completion = &mut self.memory.completion;
        if let Some(names) = names
            && let Some(outcome) = completion.accept_click(id, editor, names)
            && finish(outcome)
        {
            return (true, true);
        }
        while !self.input.typed.is_empty() {
            let event = self.input.typed.remove(0);
            let key = match event {
                Event::Key(key, modifiers) if !modifiers.control => Some(key),
                _ => None,
            };
            match (key, names) {
                (Some(Key::Up | Key::Down), Some(names)) => {
                    completion.step(editor, names, key == Some(Key::Down));
                }
                (Some(Key::Escape), Some(names))
                    if matches!(names.refers, Refers::Formula | Refers::Quantity)
                        && completion.has_rows(editor, names) =>
                {
                    completion.close();
                }
                (Some(Key::Escape), _) => {
                    self.memory.focus = None;
                    self.memory.field = None;
                    return (false, has_changed);
                }
                (Some(Key::Enter), _) => {
                    let outcome =
                        names.and_then(|names| completion.accept_key(editor, names, Way::Enter));
                    if outcome.is_none_or(&mut finish) {
                        return (true, true);
                    }
                }
                (Some(Key::Tab), _) => {
                    let is_back = self.input.modifiers.shift;
                    let outcome = names.filter(|_| !is_back);
                    let outcome =
                        outcome.and_then(|names| completion.accept_key(editor, names, Way::Tab));
                    if outcome != Some(Outcome::Open) {
                        self.memory.is_next_wanted = !is_back;
                        self.memory.is_last_wanted = is_back;
                        return (true, true);
                    }
                }
                _ => {
                    if editor.handle(&event, 1, &mut self.memory.clipboard) {
                        completion.typed();
                    }
                }
            }
        }
        (false, has_changed)
    }

    /// A line of text that can be changed. Returns the new text when it is complete:
    /// after the key Enter or a click elsewhere.
    pub fn field(&mut self, id: Id, area: Rect, entry: Entry) -> Option<String> {
        const MARGIN: f64 = 8.0;
        const BUTTON: f64 = 24.0;
        let Entry {
            value, is_wrong, ..
        } = entry;
        if self.is_enabled && std::mem::take(&mut self.memory.is_next_wanted) {
            self.edit(id, value);
            self.memory.reached = Some(area);
        }
        let response = self.touch(id, area);
        if response.is_hovered {
            self.memory.pointer = Pointer::Text;
        }
        let was_editing = self
            .memory
            .field
            .as_ref()
            .is_some_and(|field| field.0 == id);
        if self.input.pressed[0] && response.is_held && !was_editing {
            self.edit(id, value);
        }
        let mut result = None;
        let has_button = entry.names.is_some_and(|n| n.refers != Refers::Formula);
        let button = Rect {
            left: area.right - if has_button { BUTTON } else { 0.0 },
            ..area
        };
        let is_on_button = button.contains(self.input.pointer);
        if let Some(names) = entry.names
            && self.input.pressed[0]
            && response.is_held
            && was_editing
            && is_on_button
        {
            self.memory.completion.toggle(names);
        }
        if self.memory.focus == Some(id) {
            let editor = self.memory.field.take_if(|field| field.0 == id);
            let mut editor = match editor {
                Some((_, editor)) => editor,
                None => {
                    self.edit(id, value);
                    Editor::field(value)
                }
            };
            let (is_complete, has_changed) = self.type_into(id, &mut editor, entry.names);
            if has_changed {
                result = Some(editor.text());
            }
            if is_complete {
                self.memory.focus = None;
            } else if self.memory.focus == Some(id) {
                self.memory.field = Some((id, editor));
            }
        } else if let Some((_, editor)) = self.memory.field.take_if(|field| field.0 == id) {
            result = Some(editor.text());
        }
        let result = result.filter(|text| text != value);
        let is_focused = self.memory.focus == Some(id);
        let last = self.memory.last_field.replace((id, value.to_owned()));
        if std::mem::take(&mut self.memory.is_last_wanted)
            && let Some((previous, value)) = last
        {
            self.edit(previous, &value);
        }
        let theme = self.theme;
        let edge = match (is_focused, response.is_hovered) {
            _ if is_wrong => fault(theme, value),
            (true, _) => theme.accent,
            (false, true) => theme.faint,
            _ => theme.edge,
        };
        if is_focused {
            // A ring that shows where typed text goes
            let ring = crate::theme::between(theme.accent, theme.panel);
            self.paint.fill_round(area.inset(-2.0), CORNER + 1.0, ring);
        }
        self.paint.frame(area, CORNER - 1.0, edge, theme.surface);
        let middle = area.middle()[1];
        let mut inner = Rect {
            left: area.left + MARGIN,
            right: area.right - MARGIN,
            ..area
        };
        if has_button {
            inner.right = button.left;
            let arrow = [area.right - 12.0, middle];
            self.paint.icon(Icon::Down, arrow, 15.0, self.theme.soft);
            if response.is_hovered && is_on_button {
                self.memory.pointer = Pointer::Hand;
            }
        }
        if !entry.prefix.is_empty() {
            let prefix = inner.take_left(width(entry.prefix) + 7.0);
            self.label(entry.prefix, prefix.left, middle, self.theme.faint);
        }
        let unit = width(entry.unit);
        if unit > 0.0 && unit < 0.6 * inner.width() {
            let place = inner.take_right(unit + 6.0);
            self.label(entry.unit, place.left + 6.0, middle, self.theme.faint);
        }
        let field = self.memory.field.take_if(|field| field.0 == id);
        let Some((_, mut editor)) = field else {
            let shown = result.as_deref().unwrap_or(value);
            if shown.is_empty() {
                self.short_label(entry.placeholder, inner, self.theme.faint);
            } else {
                self.short_label(shown, inner, self.theme.ink);
            }
            return result;
        };
        if let Some(names) = entry.names {
            self.memory.completion.show(id, area, &editor, names);
        }
        let text = editor.text();
        let position = |column: usize| {
            let before: String = text.chars().take(column).collect();
            width(&before)
        };
        // The cursor stays visible in long texts.
        let shift = (position(editor.cursor.column) - inner.width()).max(0.0);
        // The first click selects everything.
        let is_dragged = self.input.travelled > 3.0;
        if response.is_held && was_editing && !is_on_button && (self.input.pressed[0] || is_dragged)
        {
            let column = column_at(&text, self.input.pointer[0] - inner.left + shift, width);
            editor.cursor.column = column;
            if self.input.pressed[0] {
                editor.anchor.column = column;
            }
        }
        let clip = self.paint.set_clip(inner.common(&self.paint.clip()));
        let [start, end] = editor.selection();
        let left = inner.left - shift;
        let marked = Rect {
            left: left + position(start.column),
            right: left + position(end.column),
            top: middle - 8.0,
            bottom: middle + 8.0,
        };
        self.paint.fill(marked, self.theme.selected);
        self.label(&text, left, middle, self.theme.ink);
        let x = left + position(editor.cursor.column);
        let x = x.min(inner.right - 1.0);
        self.paint
            .fill(Rect::new(x, middle - 8.0, 1.0, 16.0), self.theme.ink);
        self.paint.set_clip(clip);
        self.memory.field = Some((id, editor));
        result
    }

    /// An editor for many lines with their numbers. `styles` gives parts of a line with
    /// their colors, and `mark` is a line with an error. Returns whether the text changed.
    pub fn text_area(
        &mut self,
        id: Id,
        area: Rect,
        editor: &mut Editor,
        styles: impl Fn(&str) -> Vec<(usize, Color)>,
        mark: Option<usize>,
    ) -> bool {
        const LINE: f64 = 18.0;
        const NUMBERS: f64 = 38.0;
        self.paint.fill(area, self.theme.surface);
        let mut inner = area;
        let numbers = inner.take_left(NUMBERS);
        let response = self.touch(
            id,
            Rect {
                right: area.right - 12.0,
                ..area
            },
        );
        if response.is_hovered {
            self.memory.pointer = Pointer::Text;
        }
        if response.is_held && self.input.pressed[0] {
            self.memory.focus = Some(id);
        }
        let is_focused = self.memory.focus == Some(id);
        let before = editor.cursor;
        let mut has_changed = false;
        if is_focused {
            let page = (area.height() / LINE) as usize;
            for event in std::mem::take(&mut self.input.typed) {
                has_changed |= editor.handle(&event, page, &mut self.memory.clipboard);
            }
        }
        if editor.cursor != before {
            let top = editor.cursor.line as f64 * LINE;
            self.show(id, area, [top, top + LINE + 8.0]);
        }
        let height = editor.lines().len() as f64 * LINE + 8.0;
        let clip = self.paint.set_clip(area.common(&self.paint.clip()));
        let offset = self.scroll(id, area, height);
        let top = area.top + 4.0 - offset;
        if response.is_held {
            let [x, y] = self.input.pointer;
            let line = ((y - top) / LINE).max(0.0) as usize;
            let line = line.min(editor.lines().len() - 1);
            let column = column_at(&editor.lines()[line], x - inner.left, code_width);
            editor.cursor = Place { line, column };
            if self.input.pressed[0] {
                if !self.input.modifiers.shift {
                    editor.anchor = editor.cursor;
                }
                if self.input.is_double {
                    editor.select_word();
                }
            }
        }
        let [start, end] = editor.selection();
        let first = (offset / LINE) as usize;
        let count = (area.height() / LINE) as usize + 2;
        for (index, text) in editor.lines().iter().enumerate().skip(first).take(count) {
            let row = Rect::new(inner.left, top + index as f64 * LINE, inner.width(), LINE);
            let middle = row.middle()[1];
            if mark == Some(index) {
                self.paint.fill(
                    Rect {
                        left: area.left,
                        ..row
                    },
                    self.theme.error_surface,
                );
            }
            let position = |column: usize| {
                let before: String = text.chars().take(column).collect();
                inner.left + code_width(&before)
            };
            if start != end && (start.line..=end.line).contains(&index) {
                let from = if index == start.line { start.column } else { 0 };
                let right = if index == end.line {
                    position(end.column)
                } else {
                    position(usize::MAX) + 5.0
                };
                self.paint.fill(
                    Rect {
                        left: position(from),
                        right,
                        ..row
                    },
                    self.theme.selected,
                );
            }
            let number = (index + 1).to_string();
            let left = numbers.right - 12.0 - text_width(&number, 8.0, Face::Code);
            self.paint
                .text(&number, [left, middle], 8.0, (self.theme.faint, Face::Code));
            let mut x = inner.left;
            let mut rest = text.as_str();
            for (length, color) in styles(text) {
                let (part, after) = rest.split_at(length.min(rest.len()));
                self.paint
                    .text(part, [x, middle], CODE, (color, Face::Code));
                x += code_width(part);
                rest = after;
            }
            if is_focused && editor.cursor.line == index {
                let x = position(editor.cursor.column);
                self.paint
                    .fill(Rect::new(x, row.top + 1.0, 1.0, LINE - 2.0), self.theme.ink);
            }
        }
        self.paint.set_clip(clip);
        has_changed
    }

    /// Ends a frame.
    pub fn finish(&mut self) {
        if self.input.released[0] {
            self.memory.active = None;
        }
        // There was no field after the last one.
        self.memory.is_next_wanted = false;
        self.memory.last_field = None;
        // Keys that nobody wanted are lost, as are clicks next to all controls.
        if self.input.pressed[0] && self.memory.active.is_none() {
            self.memory.focus = None;
        }
        let focus = self.memory.focus;
        if let Some(mut choice) = self.memory.choice.take() {
            let is_used = focus == Some(choice.id) || focus.is_some() && focus == choice.filter;
            if is_used && std::mem::take(&mut choice.is_present) {
                self.memory.choice = Some(choice);
            }
        }
        self.input.finish();
    }
}

/// The place in a line that is closest to a distance from its beginning.
fn column_at(text: &str, distance: f64, measure: fn(&str) -> f64) -> usize {
    let mut left = 0.0;
    for (column, character) in text.chars().enumerate() {
        let width = measure(character.encode_utf8(&mut [0; 4]));
        if distance < left + width / 2.0 {
            return column;
        }
        left += width;
    }
    text.chars().count()
}

/// The text, or as much of it as there is room for, with dots at the end.
fn shortened(text: &str, room: f64, face: Face) -> String {
    let width = |text: &str| text_width(text, TEXT, face);
    if width(text) <= room {
        return text.to_owned();
    }
    let mut used = width("…");
    let mut shown = String::new();
    for character in text.chars() {
        used += width(character.encode_utf8(&mut [0; 4]));
        if used > room {
            break;
        }
        shown.push(character);
    }
    shown.push('…');
    shown
}

/// How much room a text of several lines needs.
pub fn paragraph_height(text: &str, width: f64) -> f64 {
    LINE * wrapped(text, width).len() as f64
}

/// Lines that are not wider than the room.
pub fn wrapped(text: &str, width: f64) -> Vec<String> {
    let mut lines = Vec::new();
    for part in text.lines() {
        let mut line = String::new();
        for word in part.split(' ') {
            let mut word = word;
            // Paths can be longer than a line.
            while self::width(word) > width {
                if !line.is_empty() {
                    lines.push(std::mem::take(&mut line));
                }
                let ends = word.char_indices().map(|(end, _)| end).skip(1);
                let fitting = ends.take_while(|&end| self::width(&word[..end]) <= width);
                let most = fitting.last().unwrap_or(word.len());
                let end = word[..most].rfind('/').filter(|end| *end > 0);
                let (first, rest) = word.split_at(end.unwrap_or(most));
                lines.push(first.to_owned());
                word = rest;
            }
            let longer = if line.is_empty() {
                word.to_owned()
            } else {
                format!("{line} {word}")
            };
            if !line.is_empty() && crate::controls::width(&longer) > width {
                lines.push(std::mem::replace(&mut line, word.to_owned()));
            } else {
                line = longer;
            }
        }
        lines.push(line);
    }
    lines
}

/// Whether something was typed that a field would take.
pub fn is_text(event: &Event) -> bool {
    matches!(event, Event::Text(_) | Event::Pasted(_))
}
