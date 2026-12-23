//! Command line interface.

use std::error::Error;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::process::ExitCode;
use std::str::FromStr;
use std::time::Instant;

use weakform_fem::{Order, Output, Problem, SolveOptions, write_vtu};
use weakform_mesh::box_mesh;
use weakform_physics::{
    Elasticity, add_elasticity, add_heat_conduction, thermal_strain, von_mises,
};
use weakform_symbolic::Expr;

const HELP: &str = "\
Usage: weakform thermal-stress [OPTIONS]

Computes the deformation and stress of a box that is clamped at x = 0 and held
at different temperatures at both ends along x. All quantities are in SI units.

Options:
  --size X,Y,Z            Dimensions [default: 1,0.2,0.2]
  --divisions X,Y,Z       Mesh blocks per axis [default: 20,4,4]
  --conductivity VALUE    Thermal conductivity [default: 50]
  --youngs-modulus VALUE  [default: 2e11]
  --poisson-ratio VALUE   [default: 0.3]
  --expansion VALUE       Coefficient of thermal expansion [default: 1.2e-5]
  --reference VALUE       Temperature without thermal strain [default: 293.15]
  --clamped VALUE         Temperature at the clamped end [default: 293.15]
  --free VALUE            Temperature at the free end [default: 393.15]
  --output PATH           Result file in VTK format [default: thermal-stress.vtu]
  -h, --help              Show this help
";

struct ThermalStress {
    size: [f64; 3],
    divisions: [usize; 3],
    conductivity: f64,
    youngs_modulus: f64,
    poisson_ratio: f64,
    expansion: f64,
    reference: f64,
    clamped: f64,
    free: f64,
    output: String,
}

impl Default for ThermalStress {
    fn default() -> Self {
        ThermalStress {
            size: [1.0, 0.2, 0.2],
            divisions: [20, 4, 4],
            conductivity: 50.0,
            youngs_modulus: 2e11,
            poisson_ratio: 0.3,
            expansion: 1.2e-5,
            reference: 293.15,
            clamped: 293.15,
            free: 393.15,
            output: "thermal-stress.vtu".to_owned(),
        }
    }
}

fn parse_number(name: &str, text: &str) -> Result<f64, String> {
    match text.parse::<f64>() {
        Ok(value) if value.is_finite() => Ok(value),
        _ => Err(format!("{name}: \"{text}\" is not a valid number")),
    }
}

fn parse_triple<T: FromStr>(name: &str, text: &str) -> Result<[T; 3], String> {
    text.split(',')
        .map(|part| part.trim().parse().ok())
        .collect::<Option<Vec<T>>>()
        .and_then(|values| values.try_into().ok())
        .ok_or_else(|| format!("{name}: expected three numbers like 1,2,3, not \"{text}\""))
}

impl ThermalStress {
    fn parse(mut arguments: impl Iterator<Item = String>) -> Result<Self, String> {
        let mut options = ThermalStress::default();
        while let Some(name) = arguments.next() {
            let mut value = || {
                arguments
                    .next()
                    .ok_or_else(|| format!("{name}: missing value"))
            };
            let target = match name.as_str() {
                "--size" => {
                    options.size = parse_triple(&name, &value()?)?;
                    continue;
                }
                "--divisions" => {
                    options.divisions = parse_triple(&name, &value()?)?;
                    continue;
                }
                "--output" => {
                    options.output = value()?;
                    continue;
                }
                "--conductivity" => &mut options.conductivity,
                "--youngs-modulus" => &mut options.youngs_modulus,
                "--poisson-ratio" => &mut options.poisson_ratio,
                "--expansion" => &mut options.expansion,
                "--reference" => &mut options.reference,
                "--clamped" => &mut options.clamped,
                "--free" => &mut options.free,
                _ => return Err(format!("unknown option \"{name}\"")),
            };
            *target = parse_number(&name, &value()?)?;
        }
        options.validate()?;
        Ok(options)
    }

    fn validate(&self) -> Result<(), String> {
        let check = |valid: bool, message: &str| valid.then_some(()).ok_or(message.to_owned());
        check(
            self.size.iter().all(|&s| s > 0.0 && s.is_finite()),
            "--size: dimensions must be positive",
        )?;
        check(
            self.divisions.iter().all(|&n| n > 0),
            "--divisions: at least one block is needed per axis",
        )?;
        check(self.conductivity > 0.0, "--conductivity: must be positive")?;
        check(
            self.youngs_modulus > 0.0,
            "--youngs-modulus: must be positive",
        )?;
        check(
            self.poisson_ratio > -1.0 && self.poisson_ratio < 0.5,
            "--poisson-ratio: must be between -1 and 0.5",
        )
    }

    fn run(&self) -> Result<(), Box<dyn Error>> {
        let start = Instant::now();
        let mut problem = Problem::new(box_mesh(self.size, self.divisions));
        let clamped = problem.mesh().boundary("x_min").expect("side of the box");
        let free = problem.mesh().boundary("x_max").expect("side of the box");

        let temperature = problem.add_field("temperature", 1, Order::Quadratic);
        add_heat_conduction(&mut problem, temperature, &self.conductivity.into());
        problem.constrain(temperature, 0, clamped, self.clamped);
        problem.constrain(temperature, 0, free, self.free);

        let displacement = problem.add_field("displacement", 3, Order::Quadratic);
        let stress = Elasticity {
            youngs_modulus: self.youngs_modulus.into(),
            poisson_ratio: self.poisson_ratio.into(),
            free_strain: thermal_strain(
                &self.expansion.into(),
                &temperature.value(0),
                &self.reference.into(),
            ),
        }
        .stress(displacement);
        add_elasticity(&mut problem, displacement, &stress);
        for component in 0..3 {
            problem.constrain(displacement, component, clamped, 0.0);
        }

        println!(
            "Mesh: {} tetrahedra, {} unknowns",
            problem.mesh().cells().len(),
            problem.dof_count()
        );
        let mut state = problem.zero_state();
        let report = problem.solve(&mut state, &SolveOptions::default())?;
        println!(
            "Solved in {:.2} s: {} Newton and {} linear iterations, relative residual {:.1e}",
            start.elapsed().as_secs_f64(),
            report.newton_iterations,
            report.linear_iterations,
            report.residual
        );

        let equivalent = von_mises(&stress);
        let magnitude = (0..3)
            .map(|i| displacement.value(i).pow(2.0))
            .reduce(|a, b| a + b)
            .expect("three components")
            .sqrt();
        for (name, unit, expr) in [
            ("displacement", "m", &magnitude),
            ("von Mises stress", "Pa", &equivalent),
        ] {
            let values = problem.nodal_average(&state, expr)?;
            let largest = values.into_iter().fold(0.0, f64::max);
            println!("Largest {name}: {largest:.4e} {unit}");
        }

        let outputs = [
            Output {
                name: "stress".to_owned(),
                components: stress.iter().flatten().cloned().collect::<Vec<Expr>>(),
            },
            Output {
                name: "von_mises_stress".to_owned(),
                components: vec![equivalent],
            },
        ];
        let in_file = |error| format!("{}: {error}", self.output);
        let mut writer = BufWriter::new(File::create(&self.output).map_err(in_file)?);
        write_vtu(&mut writer, &problem, &state, &outputs).map_err(in_file)?;
        writer.flush().map_err(in_file)?;
        println!("Wrote {}", self.output);
        Ok(())
    }
}

fn main() -> ExitCode {
    let arguments: Vec<String> = std::env::args().skip(1).collect();
    if arguments.is_empty() || arguments.iter().any(|a| a == "-h" || a == "--help") {
        print!("{HELP}");
        return ExitCode::SUCCESS;
    }
    let result: Result<(), Box<dyn Error>> = match arguments[0].as_str() {
        "thermal-stress" => ThermalStress::parse(arguments.into_iter().skip(1))
            .map_err(Into::into)
            .and_then(|command| command.run()),
        other => Err(format!("unknown command \"{other}\", see --help").into()),
    };
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("error: {error}");
            ExitCode::FAILURE
        }
    }
}
