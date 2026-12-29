//! Names and units of the quantities that formulas can use.

/// Quantities with one name.
const SINGLE: [(&str, &str, &str); 48] = [
    ("T", "Temperature", "K"),
    ("T_gas", "Gas temperature", "K"),
    ("melted", "Melt fraction", "1"),
    ("w", "Deflection", "m"),
    ("M", "Bending moment", "N·m"),
    ("Q", "Shear force", "N"),
    ("von_mises", "Von Mises stress", "Pa"),
    ("von_mises_inside", "Von Mises stress, inner side", "Pa"),
    ("von_mises_outside", "Von Mises stress, outer side", "Pa"),
    ("bending_stress", "Bending stress", "Pa"),
    ("ep", "Equivalent plastic strain", "1"),
    ("fatigue_life", "Fatigue life (cycles)", "1"),
    ("fatigue_safety", "Fatigue safety factor", "1"),
    ("V", "Electric potential", "V"),
    ("E", "Electric field strength", "V/m"),
    ("Ve", "Electrolyte potential", "V"),
    ("ce", "Salt concentration", "mol/m³"),
    ("filling", "Particle filling", "1"),
    ("J", "Current density magnitude", "A/m²"),
    ("joule_heating", "Joule heating", "W/m³"),
    ("induction_heating", "Induction heating", "W/m³"),
    ("coil_heating", "Coil heating", "W/m³"),
    ("core_loss", "Core loss", "W/m³"),
    ("wave_heating", "Electromagnetic heating", "W/m³"),
    ("wave_energy", "Wave energy density", "J/m³"),
    ("A", "Magnetic vector potential", "Wb/m"),
    ("B", "Magnetic flux density", "T"),
    ("H", "Magnetic field strength", "A/m"),
    ("p", "Pressure", "Pa"),
    ("p_sound", "Acoustic pressure", "Pa"),
    ("pp", "Pore pressure", "Pa"),
    ("speed", "Velocity magnitude", "m/s"),
    ("shear_rate", "Shear rate", "1/s"),
    ("friction", "Wall shear stress", "Pa"),
    ("nu_t", "Eddy viscosity", "m²/s"),
    ("k_t", "Turbulent kinetic energy", "m²/s²"),
    ("omega_t", "Specific dissipation rate", "1/s"),
    ("epsilon_t", "Turbulent dissipation rate", "m²/s³"),
    ("phase", "Phase fraction", "1"),
    ("evaporation", "Evaporation rate", "kg/(m³·s)"),
    ("rho", "Density", "kg/m³"),
    ("mach", "Mach number", "1"),
    ("c", "Concentration", "mol/m³"),
    ("x", "x coordinate", "m"),
    ("y", "y coordinate", "m"),
    ("z", "z coordinate", "m"),
    ("r", "r coordinate", "m"),
    ("t", "Time", "s"),
];

/// Those with a letter for each axis, or two for tensors.
const COMPONENTS: [(&str, usize, &str, &str); 21] = [
    ("u", 1, "Displacement", "m"),
    ("v", 1, "Velocity", "m/s"),
    ("r", 1, "Rotation", "rad"),
    ("q", 1, "Heat flux", "W/m²"),
    ("I", 1, "Sound intensity", "W/m²"),
    ("s", 2, "Stress", "Pa"),
    ("e", 2, "Strain", "1"),
    ("J", 1, "Current density", "A/m²"),
    ("Je", 1, "Electrolyte current density", "A/m²"),
    ("D", 1, "Electric displacement", "C/m²"),
    ("E", 1, "Electric field", "V/m"),
    ("H", 1, "Magnetic field", "A/m"),
    ("B", 1, "Magnetic flux density", "T"),
    ("S", 1, "Energy flux", "W/m²"),
    ("w", 1, "Darcy velocity", "m/s"),
    ("n", 1, "Surface normal", "1"),
    ("M", 2, "Bending moment", "N"),
    ("N", 2, "Membrane force", "N/m"),
    ("Q", 1, "Shear force", "N/m"),
    ("mesh_", 1, "Mesh displacement", "m"),
    ("friction_", 1, "Wall shear stress", "Pa"),
];

/// The vectors of which all components are known, by the beginning of their names, with
/// what they are called.
pub fn vectors(names: &[String], axes: &[&str]) -> Vec<(String, String)> {
    /// These exist at boundaries only.
    const NORMAL: &str = "n";
    let is_known = |prefix: &str| {
        let mut components = axes.iter().map(|axis| format!("{prefix}{axis}"));
        axes.len() > 1 && components.all(|name| names.contains(&name))
    };
    let vectors = COMPONENTS.iter().filter(|(_, count, ..)| *count == 1);
    let vectors = vectors.filter(|(prefix, ..)| *prefix != NORMAL && is_known(prefix));
    let mut found: Vec<(String, String)> = vectors
        .map(|(prefix, _, label, _)| ((*prefix).to_owned(), (*label).to_owned()))
        .collect();
    // Fluxes of species have names of their own.
    let first = axes
        .first()
        .map_or(String::new(), |axis| format!("_{axis}"));
    let fluxes = names.iter().filter(|name| name.starts_with("j_"));
    for name in fluxes.filter_map(|name| name.strip_suffix(&first)) {
        if is_known(&format!("{name}_")) {
            let label = format!("Diffusive flux of {}", &name[2..]);
            found.push((format!("{name}_"), label));
        }
    }
    found
}

/// The unit of a derivative by a coordinate.
fn per_length(unit: &str) -> String {
    match unit {
        "1" => "1/m".to_owned(),
        "m" => "1".to_owned(),
        "m/s" => "1/s".to_owned(),
        _ => format!("{unit}/m"),
    }
}

/// What a quantity is called, and its unit. `species` are names of concentrations, which
/// can be anything.
pub fn describe(name: &str, species: &[String]) -> Option<(String, String)> {
    if species.iter().any(|other| other == name) {
        return Some((format!("Concentration {name}"), "mol/m³".to_owned()));
    }
    if let Some(name) = name.strip_prefix("shell_") {
        return describe(name, &[]).map(|(label, unit)| (format!("Shell: {label}"), unit));
    }
    if let Some((species, axis)) = name.strip_prefix("j_").and_then(|n| n.rsplit_once('_')) {
        let label = format!("Diffusive flux of {species}, {axis} component");
        return Some((label, "mol/(m²·s)".to_owned()));
    }
    for (start, label, unit) in [
        ("reaction_", "Reaction current density", "A/m²"),
        ("overpotential_", "Overpotential", "V"),
        ("mean_filling_", "Mean particle filling", "1"),
        ("filling_", "Surface filling", "1"),
        ("potential_", "Electrode potential", "V"),
    ] {
        if let Some(name) = name.strip_prefix(start) {
            return Some((format!("{label}, {name}"), unit.to_owned()));
        }
    }
    if let Some((_, label, unit)) = SINGLE.iter().find(|(other, ..)| *other == name) {
        return Some(((*label).to_owned(), (*unit).to_owned()));
    }
    for (prefix, count, label, unit) in COMPONENTS {
        let axes = name.strip_prefix(prefix).unwrap_or("");
        let is_axis = |axis: char| "xyzrt".contains(axis);
        if axes.len() == count && axes.chars().all(is_axis) || axes == "phi" {
            // The angle is called t next to r and z.
            let axes = axes.replace("phi", "φ").replace('t', "φ");
            return Some((format!("{label}, {axes} component"), unit.to_owned()));
        }
    }
    let (base, last) = name.rsplit_once('_')?;
    let (label, unit) = describe(base, species)?;
    match last {
        "im" => Some((format!("{label}, imaginary part"), unit)),
        "x" | "y" | "z" | "r" => Some((format!("∂{base}/∂{last}"), per_length(&unit))),
        _ => None,
    }
}

/// The unit of a result such as `max: T` in a model with a number of dimensions.
pub fn unit_of_result(value: &str, dimension: usize, species: &[String]) -> Option<String> {
    let (head, formula) = value.rsplit_once(':')?;
    let kind = head.split('(').next().unwrap_or("").trim();
    let formula = formula.trim();
    // In fewer dimensions, totals are those of a piece with a length or area of one.
    let total = |unit: &str| match dimension {
        3 => unit.to_owned(),
        2 => format!("{unit}/m"),
        _ => format!("{unit}/m²"),
    };
    let unit = match kind {
        "max" | "min" | "average" | "at" => describe(formula, species)?.1,
        "force" => total("N"),
        "port" | "far_field" => match (kind, formula) {
            (_, "decibel") => "dB".to_owned(),
            ("port", "phase") => "°".to_owned(),
            ("port", "power") if dimension == 2 => "W/m".to_owned(),
            ("port", "power") => "W".to_owned(),
            _ => return None,
        },
        "torque" => total("N·m"),
        "reaction" if formula == "T" => total("W"),
        "reaction" if formula.len() == 2 && formula.starts_with('u') => total("N"),
        _ => return None,
    };
    Some(unit).filter(|unit| unit != "1")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quantities_have_names_and_units() {
        let species = ["fuel".to_owned()];
        let text = |name: &str| {
            let (label, unit) = describe(name, &species).unwrap_or_default();
            format!("{label} [{unit}]")
        };
        assert_eq!(text("sxy"), "Stress, xy component [Pa]");
        assert_eq!(text("exy"), "Strain, xy component [1]");
        assert_eq!(text("ep"), "Equivalent plastic strain [1]");
        assert_eq!(
            text("Hz_im"),
            "Magnetic field, z component, imaginary part [A/m]"
        );
        assert_eq!(text("T_x"), "∂T/∂x [K/m]");
        assert_eq!(text("ux_y"), "∂ux/∂y [1]");
        assert_eq!(text("fuel"), "Concentration fuel [mol/m³]");
        assert_eq!(
            text("shell_Nxx"),
            "Shell: Membrane force, xx component [N/m]"
        );
        assert_eq!(text("heating"), " []");
        let unit = |value: &str, dimension| unit_of_result(value, dimension, &[]);
        assert_eq!(unit("max(a:b): T", 3).as_deref(), Some("K"));
        assert_eq!(unit("reaction(left): ux", 2).as_deref(), Some("N/m"));
        assert_eq!(unit("torque(rotor): z", 2).as_deref(), Some("N·m/m"));
        assert_eq!(unit("max: 2*T", 2), None);
    }

    #[test]
    fn vectors_have_all_components() {
        let names = "T vx vy vz sxx sxy uy j_salt_x j_salt_y qx qy nx ny T_x T_y";
        let names: Vec<String> = names.split(' ').map(str::to_owned).collect();
        let found = |axes: &[&str]| -> Vec<String> {
            let found = vectors(&names, axes).into_iter();
            found.map(|(name, _)| name).collect()
        };
        assert_eq!(found(&["x", "y"]), ["v", "q", "j_salt_"]);
        assert_eq!(found(&["x", "y", "z"]), ["v"]);
        assert!(found(&["x"]).is_empty());
    }
}
