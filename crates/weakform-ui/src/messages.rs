//! Messages with the labels of the forms in place of the keys of the file format.

use crate::catalog::{self, Input, Place, Topic};
use crate::forms::readable;

/// Replaces the keys in quotes by the labels of the forms. They belong to a topic, unless a
/// section is named next to them.
pub fn with_labels(message: &str, own: Option<&'static Topic>) -> String {
    let topic_at = |section: &str| {
        let path: Vec<String> = section.split('.').map(str::to_owned).collect();
        let place = Some(Place::Boundary);
        catalog::topic(&path, None).or_else(|| catalog::topic(&path, place))
    };
    let pieces: Vec<&str> = message.split('"').collect();
    let mut text = pieces[0].to_owned();
    let mut topic = own;
    for index in (1..pieces.len()).step_by(2) {
        let (before, word) = (pieces[index - 1], pieces[index]);
        let after = pieces.get(index + 1).copied().unwrap_or("");
        // "[section] with" and "[section]:" hold for all keys of a clause.
        let section = before
            .rsplit_once('[')
            .and_then(|(_, rest)| rest.split_once(']'));
        let ending = section.map_or(before, |(_, rest)| rest);
        match section.and_then(|(name, _)| topic_at(name)) {
            Some(named) if [":", " with", ": requires"].contains(&ending.trim_end()) => {
                topic = Some(named);
            }
            _ if ending.to_lowercase().trim_end().ends_with("study with") => {
                topic = topic_at("study");
            }
            _ if ["property ", "properties "]
                .map(|w| format!("material {w}"))
                .iter()
                .any(|w| ending.ends_with(w)) =>
            {
                topic = topic_at("material.any")
            }
            _ if ending.contains([';', '.']) || section.is_some() => topic = own,
            _ => {}
        }
        let next = after
            .strip_prefix(" in [")
            .and_then(|rest| rest.split_once(']'));
        let named = next.and_then(|(name, _)| topic_at(name));
        // Names of the user and words of formulas stay as they are.
        let last = before.split_whitespace().next_back().unwrap_or("");
        let last = last.trim_start_matches('(').to_lowercase();
        let is_name = [
            "boundary", "curve", "domain", "file", "for", "layer", "material", "name", "of",
            "variable", "vertex", "at",
        ];
        let setting = named.or(topic).and_then(|topic| topic.setting(word));
        let settings = own.map_or(&[][..], |own| &own.settings);
        let is_choice = settings
            .iter()
            .any(|setting| matches!(&setting.input, Input::OneOf(words) if words.contains(&word)));
        let is_list = message.contains("Valid values:");
        let label = match setting {
            _ if is_name.contains(&last.as_str()) => None,
            _ if is_list && is_choice => Some(readable(word)),
            Some(setting) => Some(setting.label.to_owned()),
            None => None,
        };
        let rest = after.strip_prefix(" missing");
        match (&label, rest) {
            (Some(label), Some(_)) => text += label,
            _ => text += &format!("\"{}\"", label.as_deref().unwrap_or(word)),
        }
        text += after;
    }
    text
}

/// Replaces keys behind "available:" by the labels of the forms.
pub fn with_listed_labels(message: &str, topic: &Topic) -> String {
    let Some((head, list)) = message.split_once("available: ") else {
        return message.to_owned();
    };
    let list = list.replace(" and ", ", ");
    let labels = list.split(", ").map(|key| {
        let setting = topic.setting(key.trim());
        setting.map_or(key.trim(), |setting| setting.label)
    });
    let labels: Vec<&str> = labels.collect();
    format!("{head}available: {}", labels.join(", "))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn labelled(section: &str, place: Option<Place>, message: &str) -> String {
        let path: Vec<String> = section.split('.').map(str::to_owned).collect();
        with_labels(message, catalog::topic(&path, place))
    }

    #[test]
    fn keys_in_messages_become_labels() {
        let boundary = Some(Place::Boundary);
        let cases = [
            (
                "waves.end",
                boundary,
                "\"open\" or \"impedance\" required on this boundary",
                "\"Absorbing boundary\" or \"Wave impedance\" required on this boundary",
            ),
            (
                "shell",
                None,
                "\"boundaries\", or \"surfaces\" in [geometry] required",
                "\"Shell boundaries\", or \"Surface model\" in [geometry] required",
            ),
            (
                "waves",
                None,
                "\"frequency\" missing; alternatives: [study] with \"modes\" or \"end\"",
                "Frequency missing; alternatives: [study] with \"Number of eigenmodes\" or \"End time\"",
            ),
            (
                "waves",
                None,
                "Valid values: \"out_of_plane\", \"in_plane\"",
                "Valid values: \"Out-of-plane\", \"In-plane\"",
            ),
            (
                "waves",
                None,
                "Domain \"left\": material property \"youngs_modulus\" missing",
                "Domain \"left\": material property Young's modulus missing",
            ),
            (
                "waves",
                None,
                "Domain \"left\": material properties \"density\", \"youngs_modulus\" missing",
                "Domain \"left\": material properties \"Density\", Young's modulus missing",
            ),
            // A boundary that is called like a setting
            (
                "waves",
                None,
                "Unknown boundary \"order\"",
                "Unknown boundary \"order\"",
            ),
        ];
        for (section, place, message, expected) in cases {
            assert_eq!(labelled(section, place, message), expected);
        }
    }

    #[test]
    fn listed_keys_become_labels() {
        let path = ["heat", "right"].map(str::to_owned);
        let topic = catalog::topic(&path, Some(Place::Boundary)).unwrap();
        let text = with_listed_labels("without effect; available: temperature and flux", topic);
        assert_eq!(text, "without effect; available: Temperature, Heat flux");
    }
}
