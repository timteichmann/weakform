//! Lists of names from which one is chosen.

use crate::controls::{CORNER, Id, Ui, id};
use crate::icons::Icon;
use crate::paint::Rect;
use crate::references::Target;

/// A row of a list.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Row {
    /// What is handed on when the row is chosen.
    pub value: String,
    pub title: String,
    pub remark: String,
    /// A sign with the number of its color.
    pub icon: Option<(Icon, usize)>,
    /// What stands out in the picture while the pointer is on the row.
    pub target: Option<Target>,
}

impl Row {
    pub fn new(value: &str, remark: &str) -> Self {
        Row {
            value: value.to_owned(),
            title: value.to_owned(),
            remark: remark.to_owned(),
            icon: None,
            target: None,
        }
    }

    pub fn titled(value: &str, title: &str, remark: &str) -> Self {
        Row {
            title: title.to_owned(),
            ..Row::new(value, remark)
        }
    }
}

/// The rows that contain a text, those that start with it first.
pub fn matching(rows: &[Row], text: &str) -> Vec<Row> {
    let text = text.to_lowercase();
    let mut found: Vec<(usize, &Row)> = rows
        .iter()
        .filter_map(|row| {
            let rank = match row.title.to_lowercase().find(&text) {
                Some(0) if row.title.len() == text.len() => 0,
                Some(0) => 1,
                Some(_) => 2,
                None if row.remark.to_lowercase().contains(&text) => 3,
                None => return None,
            };
            Some((rank, row))
        })
        .collect();
    found.sort_by_key(|(rank, _)| *rank);
    found.into_iter().map(|(_, row)| row.clone()).collect()
}

/// Shows rows and returns the one that was clicked. With `chosen`, they have check boxes.
pub fn list(
    ui: &mut Ui,
    control: Id,
    area: Rect,
    (rows, position): (&[Row], Option<usize>),
    chosen: Option<&[String]>,
) -> Option<usize> {
    let mut clicked = None;
    let clip = ui.paint.set_clip(area);
    let offset = ui.scroll(control, area, rows.len() as f64 * ROW);
    let names = rows.iter().map(|row| crate::controls::width(&row.title));
    let widest = names.fold(60.0, f64::max).min(area.width() * 0.6) + 20.0;
    let first = (offset / ROW) as usize;
    let count = (area.height() / ROW) as usize + 2;
    for (index, content) in rows.iter().enumerate().skip(first).take(count) {
        let top = area.top + index as f64 * ROW - offset;
        let mut row = Rect::new(area.left, top, area.width() - 10.0, ROW);
        let response = ui.touch(id((control, index)), row);
        if response.is_hovered || position == Some(index) {
            let color = if position == Some(index) {
                ui.theme.selected
            } else {
                ui.theme.hover
            };
            ui.paint.fill_round(row, CORNER, color);
        }
        if response.is_hovered {
            ui.memory.pointed.clone_from(&content.target);
        }
        if response.is_clicked {
            clicked = Some(index);
        }
        row.take_left(8.0);
        if let Some(chosen) = chosen {
            let sign = row.take_left(24.0);
            let mark = Rect::new(sign.left, sign.middle()[1] - 7.5, 15.0, 15.0);
            if chosen.contains(&content.value) {
                ui.paint.fill_round(mark, 4.0, ui.theme.accent);
                let color = ui.theme.on_accent;
                ui.paint.icon(Icon::Check, mark.middle(), 13.0, color);
            } else {
                ui.paint.frame(mark, 4.0, ui.theme.faint, ui.theme.surface);
            }
        }
        if let Some((icon, kind)) = content.icon {
            let sign = row.take_left(26.0);
            let at = [sign.left + 9.0, sign.middle()[1]];
            ui.paint.icon(icon, at, 17.0, ui.theme.kinds[kind]);
        }
        let mut label = row.take_left(widest);
        if content.remark.is_empty() {
            label.right = row.right;
        }
        label.right -= 10.0;
        ui.short_label(&content.title, label, ui.theme.ink);
        ui.short_label(&content.remark, row, ui.theme.faint);
    }
    ui.paint.set_clip(clip);
    clicked
}

/// The height of a row.
pub const ROW: f64 = 28.0;
