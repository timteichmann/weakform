//! Writes what is visible to files.

use std::collections::{BTreeMap, HashSet};
use std::io::{self, BufWriter, Write};
use std::path::Path;

use weakform_render::{Curves, Picture, SAMPLING, Scene, Style, View, write_png};

use crate::app::{Model, Tab};
use crate::list::Row;
use crate::popup::{Popup, Purpose};

/// What a file contains.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Content {
    Image,
    /// Values separated by commas.
    Table,
}

impl Content {
    const ALL: [(&str, Content); 2] = [("Image", Content::Image), ("Table", Content::Table)];

    pub fn ending(self) -> &'static str {
        match self {
            Content::Image => ".png",
            Content::Table => ".csv",
        }
    }
}

/// A name as an entry of a table, in quotation marks if it needs them.
fn quoted(name: &str) -> String {
    match name.contains([',', '"', '\n']) {
        true => format!("\"{}\"", name.replace('"', "\"\"")),
        false => name.to_owned(),
    }
}

/// The values of all curves at a coordinate.
type Values = (f64, Vec<Option<f64>>);

/// Curves with one row for each coordinate that occurs. Where a curve jumps, it has two.
fn curve_table(curves: &Curves) -> String {
    let count = curves.series.len();
    let mut rows: BTreeMap<(u64, usize), Values> = BTreeMap::new();
    // Bits in the order of the numbers
    let order = |x: f64| match x.is_sign_negative() {
        true => !x.to_bits(),
        false => x.to_bits() | 1 << 63,
    };
    for (index, series) in curves.series.iter().enumerate() {
        for &[x, y] in series.parts.iter().flatten() {
            let mut repetition = 0;
            loop {
                let row = rows.entry((order(x + 0.0), repetition));
                let (_, values) = row.or_insert_with(|| (x, vec![None; count]));
                if values[index].is_none() {
                    values[index] = Some(y);
                    break;
                }
                repetition += 1;
            }
        }
    }
    let names = curves.series.iter().map(|series| quoted(&series.name));
    let head: Vec<String> = std::iter::once(quoted(&curves.axis)).chain(names).collect();
    let mut text = head.join(",") + "\n";
    for (x, values) in rows.values() {
        text += &x.to_string();
        for value in values {
            text.push(',');
            if let Some(value) = value {
                text += &value.to_string();
            }
        }
        text.push('\n');
    }
    text
}

/// The positions of a surface with their values.
fn scene_table(scene: &Scene) -> String {
    let count = if scene.view == View::Plane { 2 } else { 3 };
    let names = scene.axes.iter().take(count).map(|name| quoted(name));
    let title = quoted(&scene.title);
    let head: Vec<String> = names.chain([title]).collect();
    let mut text = head.join(",") + "\n";
    let mut known = HashSet::new();
    let corners = scene.triangles.iter();
    for (corner, value) in corners.flat_map(|t| t.corners.into_iter().zip(t.values)) {
        // Domains with other values may meet at a position.
        let key = (corner.map(f64::to_bits), value.to_bits());
        if value.is_finite() && known.insert(key) {
            for x in &corner[..count] {
                text += &format!("{x},");
            }
            text += &format!("{value}\n");
        }
    }
    text
}

impl Model {
    /// What the present tab shows.
    fn picture(&self) -> Option<Picture> {
        let solved = self.solved.as_ref();
        match self.tab {
            Tab::Sketch | Tab::Drawing | Tab::Text => None,
            Tab::Mesh => Some(Picture::Scene(self.visible_mesh()?.scene.clone())),
            Tab::Quantity => self.shown.as_ref().map(|(_, picture)| picture.clone()),
            Tab::Plot(index) => solved?.outcomes[self.outcome].pictures.get(index).cloned(),
            Tab::History(index) => solved?.histories.get(index).cloned().map(Picture::Curves),
        }
    }

    /// Asks for a file for what is visible.
    pub(crate) fn offer_export(&mut self, at: [f64; 2]) {
        let has_table = match self.picture() {
            Some(Picture::Scene(scene)) => scene.parts.is_empty() && !scene.is_deformed,
            Some(Picture::Curves(_)) => true,
            None => return,
        };
        let contents = Content::ALL.iter();
        let contents = contents.filter(|(_, content)| has_table || *content != Content::Table);
        let rows = contents.map(|(name, content)| Row::new(name, content.ending()));
        self.popup = Some(Popup::menu(rows.collect(), at, |model, name| {
            let content = Content::ALL.iter().find(|(known, _)| *known == name);
            let content = content.map_or(Content::Image, |(_, content)| *content);
            let name = model.name();
            let name = name.strip_suffix(".model").unwrap_or(&name);
            let part = match model.tab {
                Tab::Quantity => model.quantity.clone(),
                Tab::Plot(index) | Tab::History(index) => format!("plot_{}", index + 1),
                _ => "mesh".to_owned(),
            };
            let name = format!("{name}_{part}{}", content.ending());
            let purpose = Purpose::Export(content);
            model.popup = Some(Popup::save(model.directory(), purpose, &name));
        }));
    }

    pub(crate) fn export(&mut self, content: Content, path: &Path) {
        let written = self.picture().map(|picture| match content {
            Content::Image => self.write_image(picture, path),
            Content::Table => {
                let text = match &picture {
                    Picture::Scene(scene) => scene_table(scene),
                    Picture::Curves(curves) => curve_table(curves),
                };
                std::fs::write(path, text)
            }
        });
        self.note = match written {
            None => None,
            Some(Ok(())) => Some((format!("Exported: {}", path.display()), true)),
            Some(Err(error)) => {
                let text = format!("Export failed: {}: {error}", path.display());
                Some((text, false))
            }
        };
    }

    /// Writes a picture as it is on the screen, but in the colors of documents and with
    /// more pixels.
    fn write_image(&self, mut picture: Picture, path: &Path) -> io::Result<()> {
        const DETAIL: usize = 2;
        let (shown, scale) = self.viewer.size().unwrap_or(([900, 600], 1.0));
        let size = shown.map(|size| size * DETAIL);
        let scale = scale * DETAIL as f64;
        let style = Style::default();
        match &mut picture {
            Picture::Scene(scene) => {
                (scene.size, scene.scale, scene.style) = (size, scale, style);
                scene.sampling = SAMPLING;
                scene.marked.clear();
                scene.marked_parts.clear();
                scene.has_legend = true;
                scene.inner.clear();
                scene.lines.clear();
            }
            Picture::Curves(curves) => {
                (curves.size, curves.scale, curves.style) = (size, scale, style);
            }
        }
        let mut file = BufWriter::new(std::fs::File::create(path)?);
        write_png(&mut file, &picture.draw())?;
        file.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use weakform_render::{Series, Triangle};

    #[test]
    fn tables_have_all_values_once() {
        let series = |name: &str, points: &[[f64; 2]]| Series {
            name: name.to_owned(),
            parts: vec![points.to_vec()],
        };
        let curves = Curves {
            title: String::new(),
            series: vec![
                series("a", &[[-1.0, 1.0], [0.0, 2.0], [0.0, 3.0]]),
                series("b, c", &[[-2.0, 4.0], [0.0, 5.0]]),
            ],
            axis: "x".to_owned(),
            range: [None; 2],
            is_logarithmic: false,
            size: [10, 10],
            scale: 1.0,
            style: Style::default(),
        };
        let expected = "x,a,\"b, c\"\n-2,,4\n-1,1,\n0,2,5\n0,3,\n";
        assert_eq!(curve_table(&curves), expected);

        let triangle = Triangle {
            corners: [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            values: [1.0, 2.0, f64::NAN],
            sides: [weakform_render::Side::Hidden; 3],
            tag: 0,
        };
        let scene = Scene {
            title: "T".to_owned(),
            triangles: vec![triangle; 2],
            axes: ["x", "y", ""].map(str::to_owned),
            ..Scene::default()
        };
        assert_eq!(scene_table(&scene), "x,y,T\n0,0,1\n1,0,2\n");
    }
}
