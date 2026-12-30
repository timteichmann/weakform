//! Signs that are drawn with lines.

/// Signs on buttons and for the sections of a model.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Icon {
    Add,
    Cross,

    Down,
    Right,
    List,
    Copy,
    Check,
    Fit,
    Undo,
    Redo,
    New,
    Open,
    Save,
    Export,
    Play,
    Stop,
    Sun,
    Moon,
    Trash,
    Warning,
    Minimize,
    Maximize,
    Restore,
    Cube,
    Front,
    Side,
    Top,
    Mesh,
    Sliders,
    Function,
    Layers,
    Flame,
    Beam,
    Waves,
    Bolt,
    Magnet,
    Sound,
    Drops,
    Clock,
    Chart,
    Picture,
    Boundary,
    Arrow,
    Point,
    Line,
    Rectangle,
    Arc,
    Circle,
    Domain,
    Grid,
    Link,
    Clip,
    Revolve,
    Eye,
    Hidden,
}

impl Icon {
    /// Lines in a square with sides of 24 units: `M` begins at a point, `L` leads to
    /// others, and `O` is an ellipse with its middle, radii and first and last angle.
    fn path(self) -> &'static str {
        match self {
            Icon::Link => "O 8.5 12 5.5 5.5 0 360 O 15.5 12 5.5 5.5 0 360",
            Icon::Clip => {
                "M 7 10.5 L 7 6 L 12 3.5 L 17 6 L 17 8 M 7 14 L 7 18 L 12 20.5 L 17 18 L 17 11.5 M 2.5 15 L 21.5 7.5"
            }
            Icon::Eye => {
                "M 2.5 12 L 6 8.2 L 10 6.3 L 14 6.3 L 18 8.2 L 21.5 12 L 18 15.8 L 14 17.7 L 10 17.7 L 6 15.8 L 2.5 12 O 12 12 2.8 2.8 0 360"
            }
            Icon::Hidden => {
                "M 2.5 12 L 6 8.2 L 10 6.3 L 14 6.3 L 18 8.2 L 21.5 12 L 18 15.8 L 14 17.7 L 10 17.7 L 6 15.8 L 2.5 12 M 5 19 L 19 5"
            }
            Icon::Revolve => {
                "M 12 2.5 L 12 8 M 12 11 L 12 21.5 O 12 12 8.5 4 -50 235 M 7 5.5 L 7.2 8.8 L 4 9.6"
            }
            Icon::Add => "M 12 5 L 12 19 M 5 12 L 19 12",
            Icon::Cross => "M 7 7 L 17 17 M 17 7 L 7 17",
            Icon::Down => "M 7 10 L 12 15 L 17 10",
            Icon::Copy => "M 4 4 L 15 4 L 15 15 L 4 15 L 4 4 M 18 9 L 20 9 L 20 20 L 9 20 L 9 18",
            Icon::List => {
                "M 4 6 L 5 6 M 9 6 L 20 6 M 4 12 L 5 12 M 9 12 L 20 12 M 4 18 L 5 18 M 9 18 L 20 18"
            }
            Icon::Right => "M 10 7 L 15 12 L 10 17",
            Icon::Check => "M 5 12.5 L 10 17.5 L 19 7",
            Icon::Fit => {
                "M 4 9 L 4 4 L 9 4 M 15 4 L 20 4 L 20 9 M 20 15 L 20 20 L 15 20 M 9 20 L 4 20 L 4 15"
            }
            Icon::Undo => "M 9 4 L 4 9 L 9 14 M 4 9 L 14 9 O 14 14.5 5.5 5.5 -90 90 L 9 20",
            Icon::Redo => "M 15 4 L 20 9 L 15 14 M 20 9 L 10 9 O 10 14.5 5.5 5.5 270 90 L 15 20",
            Icon::New => {
                "M 14 3 L 6 3 L 6 21 L 19 21 L 19 8 L 14 3 L 14 8 L 19 8 M 12.5 11.5 L 12.5 17.5 M 9.5 14.5 L 15.5 14.5"
            }
            Icon::Open => {
                "M 3 19 L 3 5 L 9 5 L 11 8 L 20 8 L 20 11 M 3 19 L 6.5 11 L 22 11 L 18.5 19 L 3 19"
            }
            Icon::Save => {
                "M 4 4 L 16 4 L 20 8 L 20 20 L 4 20 L 4 4 M 8 4 L 8 9 L 15 9 L 15 4 M 7 20 L 7 13 L 17 13 L 17 20"
            }
            Icon::Export => {
                "M 12 15 L 12 3.5 M 7.5 8 L 12 3.5 L 16.5 8 M 5 13 L 5 20 L 19 20 L 19 13"
            }
            Icon::Play => {
                "M 8 5.5 L 18 12 L 8 18.5 L 8 5.5 M 9.5 8 L 15.5 12 L 9.5 16 L 9.5 8 M 11 10.5 L 13 12 L 11 13.5 L 11 10.5"
            }
            Icon::Stop => {
                "M 7 7 L 17 7 L 17 17 L 7 17 L 7 7 M 9 9 L 15 9 L 15 15 L 9 15 L 9 9 M 11 12 L 13 12"
            }
            Icon::Sun => {
                "O 12 12 4 4 0 360 M 12 2.5 L 12 4.5 M 12 19.5 L 12 21.5 M 2.5 12 L 4.5 12 M 19.5 12 L 21.5 12 M 5.3 5.3 L 6.7 6.7 M 17.3 17.3 L 18.7 18.7 M 5.3 18.7 L 6.7 17.3 M 17.3 6.7 L 18.7 5.3"
            }
            Icon::Moon => "O 12 12 8.5 8.5 10 280 O 16.6 7.2 6.9 6.9 207 63",
            Icon::Trash => {
                "M 4 6.5 L 20 6.5 M 9 6.5 L 9 3.5 L 15 3.5 L 15 6.5 M 6 6.5 L 7 20.5 L 17 20.5 L 18 6.5 M 10 10.5 L 10.3 16.5 M 14 10.5 L 13.7 16.5"
            }
            Icon::Warning => {
                "M 12 4 L 21.5 20 L 2.5 20 L 12 4 M 12 10 L 12 14.5 M 12 17.2 L 12 17.3"
            }
            Icon::Minimize => "M 6 12 L 18 12",
            Icon::Maximize => "M 6.5 6.5 L 17.5 6.5 L 17.5 17.5 L 6.5 17.5 L 6.5 6.5",
            Icon::Restore => {
                "M 5.5 9 L 15 9 L 15 18.5 L 5.5 18.5 L 5.5 9 M 9 9 L 9 5.5 L 18.5 5.5 L 18.5 15 L 15 15"
            }
            Icon::Cube => {
                "M 12 3 L 20 7.5 L 20 16.5 L 12 21 L 4 16.5 L 4 7.5 L 12 3 M 4 7.5 L 12 12 L 20 7.5 M 12 12 L 12 21"
            }
            Icon::Front => {
                "M 4 8 L 16 8 L 16 20 L 4 20 L 4 8 M 6.5 14 L 13.5 14 M 10 10.5 L 10 17.5 M 4 8 L 8 4 L 20 4 L 20 16 L 16 20 M 16 8 L 20 4"
            }
            Icon::Side => {
                "M 4 8 L 16 8 L 16 20 L 4 20 L 4 8 M 4 8 L 8 4 L 20 4 L 20 16 L 16 20 M 16 8 L 20 4 M 18 9 L 18 15"
            }
            Icon::Top => {
                "M 4 8 L 16 8 L 16 20 L 4 20 L 4 8 M 4 8 L 8 4 L 20 4 L 20 16 L 16 20 M 16 8 L 20 4 M 9 6 L 15 6"
            }
            Icon::Mesh => "M 4 20 L 12 4 L 20 20 L 4 20 M 8 12 L 16 12 L 12 20 L 8 12",
            Icon::Sliders => {
                "M 3 7 L 13 7 M 18 7 L 21 7 O 15.5 7 2.5 2.5 0 360 M 3 17 L 6 17 M 11 17 L 21 17 O 8.5 17 2.5 2.5 0 360"
            }
            Icon::Function => {
                "O 15 6.5 2.5 2.5 -20 -180 L 11.5 17 O 9 17.5 2.5 2.5 0 160 M 8 11 L 15 11"
            }
            Icon::Layers => {
                "M 12 3 L 21 8 L 12 13 L 3 8 L 12 3 M 3 12.5 L 12 17.5 L 21 12.5 M 3 17 L 12 22 L 21 17"
            }
            Icon::Flame => {
                "M 12 2.5 L 13 6 L 16.5 9.5 L 18 13 O 12 14.5 6.3 6.5 -14 194 L 6.5 10.5 L 8.5 12.5 L 10 7.5 L 12 2.5"
            }
            Icon::Beam => {
                "M 4 4 L 4 20 M 4 8 L 20 11 L 20 16 L 4 14 M 1.5 7 L 4 4.5 M 1.5 13 L 4 10.5 M 1.5 19 L 4 16.5"
            }
            Icon::Waves => {
                "O 6 8 3 2.5 180 360 O 12 8 3 2.5 180 0 O 18 8 3 2.5 180 360 M 3 16 O 6 16 3 2.5 180 360 O 12 16 3 2.5 180 0 O 18 16 3 2.5 180 360"
            }
            Icon::Bolt => "M 13 3 L 5 13.5 L 11.5 13.5 L 10.5 21 L 19 10 L 12.5 10 L 13 3",
            Icon::Magnet => {
                "M 5 4 L 5 12 O 12 12 7 7.5 180 0 L 19 4 L 15 4 L 15 12 O 12 12 3 3.5 0 180 L 9 4 L 5 4 M 5 8 L 9 8 M 15 8 L 19 8"
            }
            Icon::Sound => {
                "M 4 9.5 L 8 9.5 L 12 5.5 L 12 18.5 L 8 14.5 L 4 14.5 L 4 9.5 M 15.5 9 O 12.5 12 4 4.5 -42 42 M 18.5 6 O 12.5 12 8 8.5 -45 45"
            }
            Icon::Drops => {
                "M 9 4 L 5 10 O 9 12 4.6 4.6 -205 25 L 9 4 M 17 12 L 15 15.5 O 17 17 2.6 2.6 -215 35 L 17 12"
            }
            Icon::Clock => "O 12 12 9 9 0 360 M 12 7 L 12 12.5 L 15.5 14.5",
            Icon::Chart => "M 4 4 L 4 20 L 20 20 M 7.5 15 L 11.5 10 L 14.5 13 L 19.5 6",
            Icon::Picture => {
                "M 3.5 5 L 20.5 5 L 20.5 19 L 3.5 19 L 3.5 5 O 8.5 9.5 1.7 1.7 0 360 M 4 17 L 9.5 13 L 12.5 15.5 L 16.5 10.5 L 20 14.5"
            }
            Icon::Arrow => {
                "M 6 3.5 L 6 18 L 9.8 14.5 L 12.5 20.5 L 15 19.3 L 12.4 13.6 L 17.5 13.3 L 6 3.5"
            }
            Icon::Point => "O 12 12 2.6 2.6 0 360 O 12 12 1 1 0 360",
            Icon::Line => "M 6 18 L 18 6 O 5 19 1.8 1.8 0 360 O 19 5 1.8 1.8 0 360",
            Icon::Rectangle => "M 4 6 L 20 6 L 20 18 L 4 18 L 4 6",
            Icon::Arc => "O 5 19 14 14 -90 0 O 5 19 1.2 1.2 0 360",
            Icon::Circle => "O 12 12 8 8 0 360 O 12 12 1 1 0 360",
            Icon::Domain => {
                "M 4 7 L 14 4 L 20 11 L 16 20 L 6 18 L 4 7 M 12 8.5 L 12 15.5 M 8.5 12 L 15.5 12"
            }
            Icon::Grid => {
                "M 4 9 L 20 9 M 4 15 L 20 15 M 9 4 L 9 20 M 15 4 L 15 20 O 15 9 2 2 0 360"
            }
            Icon::Boundary => {
                "M 5 17 L 10 7 L 19 7 O 10 7 1.8 1.8 0 360 O 5 17 1.8 1.8 0 360 O 19 7 1.8 1.8 0 360"
            }
        }
    }

    /// The lines of the sign.
    pub fn lines(self) -> Vec<[[f64; 2]; 2]> {
        let mut lines = Vec::new();
        let mut last: Option<[f64; 2]> = None;
        let mut words = self.path().split(' ').peekable();
        while let Some(command) = words.next() {
            let mut numbers: Vec<f64> = Vec::new();
            while let Some(number) = words.peek().and_then(|word| word.parse().ok()) {
                numbers.push(number);
                words.next();
            }
            let points = match (command, &numbers[..]) {
                ("O", &[x, y, width, height, from, to]) => {
                    const STEP: f64 = 15.0;
                    let steps = ((to - from).abs() / STEP).ceil();
                    if (to - from).abs() == 360.0 {
                        last = None;
                    }
                    let place = |step: usize| {
                        let angle = from + (to - from) * step as f64 / steps;
                        let (sin, cos) = angle.to_radians().sin_cos();
                        [x + width * cos, y + height * sin]
                    };
                    (0..=steps as usize).map(place).collect()
                }
                ("M", _) => {
                    last = None;
                    numbers.as_chunks().0.to_vec()
                }
                _ => numbers.as_chunks().0.to_vec(),
            };
            for point in points {
                lines.extend(last.map(|last| [last, point]));
                last = Some(point);
            }
        }
        lines
    }
}

/// The sign of a section, and which of the colors for kinds of sections it has.
pub fn section_icon(root: &str) -> (Icon, usize) {
    match root {
        "parameters" => (Icon::Sliders, 0),
        "functions" | "table" => (Icon::Function, 0),
        "boundaries" => (Icon::Boundary, 0),
        "mesh" | "refinement" | "moving_mesh" | "rotation" | "sector" => (Icon::Mesh, 0),
        "material" | "film" | "layer" => (Icon::Layers, 1),
        "heat" | "radiation" => (Icon::Flame, 2),
        "solid" | "plate" | "beam" | "shell" | "remote" | "bolt" | "fatigue" => (Icon::Beam, 2),
        "flow" | "gas" | "phases" => (Icon::Waves, 2),
        "electric" | "semiconductor" | "particles" | "rays" | "waves" | "far_field" => {
            (Icon::Bolt, 2)
        }
        "magnetic" | "coil" => (Icon::Magnet, 2),
        "sound" => (Icon::Sound, 2),
        "porous" | "species" | "electrolyte" | "electrode" | "reaction" => (Icon::Drops, 2),
        "equation" | "inner" | "state" | "global" => (Icon::Function, 2),
        "coupling" => (Icon::Link, 2),
        "study" | "sweep" | "optimization" => (Icon::Clock, 3),
        "results" | "graph" | "fields" | "output" => (Icon::Chart, 3),
        "plot" => (Icon::Picture, 3),
        _ => (Icon::Cube, 0),
    }
}
