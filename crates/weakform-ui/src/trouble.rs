//! What is wrong with a model or missing in it.

use crate::app::{Model, NO_DOMAIN, NO_PHYSICS, Page, Tab};
use crate::catalog::Input;
use crate::worker::Problem;

impl Model {
    /// Whether something is only missing, as after a condition was added without its value.
    pub fn is_incomplete(&self, problem: &Problem) -> bool {
        if problem.message.ends_with(" missing") {
            return true;
        }
        let Some(line) = problem.line else {
            return false;
        };
        let parts = self.parts();
        let part = parts
            .iter()
            .find(|part| (part.line..part.end).contains(&line));
        let Some(part) = part else { return false };
        let Some(item) = part.items.iter().find(|item| item.line == line) else {
            // A section for conditions without any
            return part.items.is_empty() && part.path.len() > 1;
        };
        let setting = self
            .topic_of(part)
            .and_then(|topic| topic.setting(&item.key));
        let is_switch = setting.is_some_and(|setting| matches!(setting.input, Input::Switch));
        !is_switch && item.value.split(',').any(|value| value.trim().is_empty())
    }

    /// Selects what is wrong or missing.
    pub fn go_to_problem(&mut self, problem: &Problem) {
        if problem.message == NO_DOMAIN && self.has_tab(Tab::Sketch) {
            self.tab = Tab::Sketch;
        }
        let Some(line) = problem.line else {
            self.show_page(match problem.message == NO_DOMAIN {
                true => Page::Geometry,
                false => Page::Physics,
            });
            self.selected_section = None;
            self.picked.clear();
            return;
        };
        let parts = self.parts();
        let part = parts.iter().find(|p| (p.line..p.end).contains(&line));
        if let Some(part) = part.filter(|_| self.tab != Tab::Text) {
            self.select(part.name());
            return;
        }
        self.tab = Tab::Text;
        self.editor.go_to(line);
        self.wanted_line = Some(line);
    }

    /// Solves the model, or shows why this is not possible yet.
    pub fn solve_or_explain(&mut self) {
        match self.known_problem().cloned() {
            Some(problem) => self.go_to_problem(&problem),
            None => self.solve(),
        }
    }

    /// What is known to be wrong with the present text.
    pub(crate) fn known_problem(&self) -> Option<&Problem> {
        let is_known = self.check_start.is_none() && self.editor.text() == self.checked;
        self.problem.as_ref().filter(|_| is_known)
    }

    /// Whether there are neither physics nor mistakes yet.
    pub fn is_begun(text: &str) -> bool {
        text == NO_PHYSICS || text == NO_DOMAIN
    }
}
