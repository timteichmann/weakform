//! Which properties the physics need from a material.

use weakform_model::{InactiveCoupling, Need};

use crate::app::Model;
use crate::catalog::{Setting, Topic};
use crate::controls::{ROW, Ui, id, width};
use crate::icons::section_icon;
use crate::list::Row;
use crate::outline::Part;
use crate::paint::Rect;

/// Height of a row of the list.
const SLIM: f64 = 26.0;

/// Entries of a material that are no properties.
const OTHERS: [&str; 3] = ["domains", "like", "temperature_dependent"];

impl Model {
    /// What the physics need from a material, each property once for a physics.
    fn needs_of(&self, material: &str) -> Vec<Need> {
        let needs = self.mesh.as_ref().map_or(&[][..], |mesh| &mesh.needs);
        let mut found: Vec<Need> = Vec::new();
        for need in needs {
            let is_known =
                |other: &Need| other.physics == need.physics && other.property == need.property;
            if need.material.as_deref() == Some(material) && !found.iter().any(is_known) {
                found.push(need.clone());
            }
        }
        found
    }

    fn title_of_physics(&self, section: &str) -> String {
        let path: Vec<String> = section.split('.').map(str::to_owned).collect();
        self.physics_title(&path)
    }

    /// The properties by the physics that use them, and those that nothing uses.
    pub(crate) fn need_rows(
        &mut self,
        ui: &mut Ui,
        rows: &mut Rect,
        part: &Part,
        topic: &'static Topic,
    ) {
        let theme = ui.theme;
        let section = part.name();
        let needs = self.needs_of(&section);
        let mut physics: Vec<&str> = Vec::new();
        for need in &needs {
            if !need.physics.is_empty() && !physics.contains(&need.physics.as_str()) {
                physics.push(&need.physics);
            }
        }
        for name in physics {
            rows.take_top(6.0);
            let title = self.title_of_physics(name);
            ui.title(&title, rows.take_top(SLIM), theme.soft);
            let own = needs.iter().filter(|need| need.physics == name);
            let own = own.filter_map(|need| Some((need, topic.setting(&need.property)?)));
            let (given, lacking): (Vec<_>, Vec<_>) = own.partition(|(need, _)| need.is_given);
            for (need, setting) in lacking {
                let row = rows.take_top(SLIM);
                let (text, color) = match need.effect {
                    _ if need.is_required => ("Required".to_owned(), theme.error),
                    effect => {
                        let effect = effect.unwrap_or("Optional");
                        (format!("{effect}: off"), theme.faint)
                    }
                };
                let control = id(("need", name, setting.key));
                if Self::plain_row(ui, control, row, false) {
                    self.add_setting(&section, setting);
                }
                let state = self.labelled(ui, row, setting.label);
                ui.short_label(&text, state, color);
            }
            if !given.is_empty() {
                // They have fields of their own above.
                let labels = given.iter().map(|(_, setting)| setting.label);
                let text = format!("Given: {}", labels.collect::<Vec<_>>().join(", "));
                let used = ui.paragraph(&text, *rows, theme.faint);
                rows.take_top(used);
            }
        }
        let is_complete = self.mesh.as_ref().is_some_and(|mesh| mesh.has_all_needs);
        let items = part.items.iter().filter(|_| is_complete);
        let unused = items.filter(|item| {
            let is_used = needs.iter().any(|need| need.property == item.key);
            !is_used && !OTHERS.contains(&item.key.as_str())
        });
        let labels = unused.filter_map(|item| Some(topic.setting(&item.key)?.label));
        let labels: Vec<&str> = labels.collect();
        if !labels.is_empty() {
            rows.take_top(6.0);
            ui.title("Not used", rows.take_top(SLIM), theme.soft);
            let used = ui.paragraph(&labels.join(", "), *rows, theme.faint);
            rows.take_top(used);
        }
        rows.take_top(6.0);
    }

    /// Lists the properties that the physics lack first, with the reason.
    pub(crate) fn sort_by_need(&self, section: &str, settings: &mut [(&'static Setting, Row)]) {
        let needs = self.needs_of(section);
        let mut lacking: Vec<&Need> = needs.iter().filter(|need| !need.is_given).collect();
        let inactive = self.mesh.as_ref().map_or(&[][..], |mesh| &mesh.inactive);
        let is_coupling = |need: &Need| inactive.iter().any(|c| c.property == need.property);
        lacking.sort_by_key(|need| (!need.is_required, !is_coupling(need)));
        for (setting, row) in settings.iter_mut() {
            let need = lacking.iter().find(|need| need.property == setting.key);
            if let Some(need) = need {
                row.remark = match (need.is_required, need.effect) {
                    (false, Some(effect)) => effect.to_owned(),
                    _ => format!("Required: {}", self.title_of_physics(&need.physics)),
                };
            }
        }
        settings.sort_by_key(|(setting, _)| {
            let place = lacking.iter().position(|need| need.property == setting.key);
            place.unwrap_or(usize::MAX)
        });
    }

    /// The rows of couplings for which a material lacks a property.
    pub(crate) fn inactive_rows(&mut self, ui: &mut Ui, rows: &mut Rect) {
        let mesh = self.mesh.as_ref();
        let inactive = mesh.map_or(Vec::new(), |mesh| mesh.inactive.clone());
        for coupling in inactive {
            self.inactive_row(ui, rows, &coupling);
        }
    }

    fn inactive_row(&mut self, ui: &mut Ui, rows: &mut Rect, coupling: &InactiveCoupling) {
        let theme = ui.theme;
        let mut row = rows.take_top(ROW);
        let control = id(("inactive", &coupling.sections, &coupling.property));
        let is_clicked = Self::plain_row(ui, control, row, false);
        let [first, second] = coupling
            .sections
            .each_ref()
            .map(|section| self.title_of_physics(section));
        let path = ["material".to_owned(), String::new()];
        let topic = crate::catalog::topic(&path, None);
        let setting = topic.and_then(|topic| topic.setting(&coupling.property));
        let label = setting.map_or(coupling.property.as_str(), |setting| setting.label);
        let title = format!("{first} → {second}");
        let remark = format!(
            "Inactive: {label} missing ({})",
            coupling.domains.join(", ")
        );
        if ui.is_over(row) {
            ui.memory.hint = Some((row, format!("{title}: {remark}")));
        }
        row.take_left(18.0);
        let (icon, _) = section_icon("coupling");
        let at = [row.left + 10.0, row.middle()[1]];
        ui.paint.icon(icon, at, 17.0, theme.faint);
        row.take_left(26.0);
        ui.short_label(&title, row, theme.faint);
        row.take_left(width(&title) + 12.0);
        if row.width() >= 30.0 {
            ui.short_label("Off", row, theme.faint);
        }
        // The property can be added there.
        if let Some(material) = coupling.materials.first().filter(|_| is_clicked) {
            self.select(material.clone());
        }
    }
}
