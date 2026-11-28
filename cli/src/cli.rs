mod ctrlc_terminator;
mod logger;

use crate::args::MainCli;
use anyhow::{Context, Result};
use clap::Parser;
use ctrlc_terminator::CtrlCTerminator;
use log::info;
use sparrow::consts::{LOG_LEVEL_FILTER_DEBUG, LOG_LEVEL_FILTER_RELEASE};
use sparrow::solver::{Algorithm, safe_name, solve, write_result};
use sparrow::util::io;
use sparrow::util::svg_exporter::SvgExporter;
use std::fs;
use std::path::Path;

pub const LIVE_DIR: &str = "data/live";

pub fn run() -> Result<()> {
    let args = MainCli::parse();
    let config = args.configure()?;
    fs::create_dir_all(&args.output_dir)?;
    let log_file_path = args.output_dir.join("log.txt");
    let level = if cfg!(debug_assertions) {
        LOG_LEVEL_FILTER_DEBUG
    } else {
        LOG_LEVEL_FILTER_RELEASE
    };
    logger::init_logger(level, &log_file_path)?;
    let (ext_instance, initial) = io::read_spp_input(Path::new(&args.input))?;
    info!(
        "[MAIN] algorithm: {}, input: {}",
        config.algorithm, ext_instance.name
    );
    info!("[MAIN] system time: {}", jiff::Timestamp::now());
    let name = safe_name(&ext_instance.name);
    let intermediate =
        if matches!(config.algorithm, Algorithm::Sparrow) && !cfg!(feature = "only_final_svg") {
            let path = args.output_dir.join(format!("sols_{name}"));
            Some(
                path.to_str()
                    .context("intermediate SVG path must be valid UTF-8")?
                    .to_owned(),
            )
        } else {
            None
        };
    let live = cfg!(feature = "live_svg").then(|| format!("{LIVE_DIR}/.live_solution.svg"));
    let mut listener = SvgExporter::new(None, intermediate, live);
    let result = solve(
        &ext_instance,
        initial.as_ref(),
        &config,
        &mut listener,
        &mut CtrlCTerminator::new(),
    )?;
    write_result(&result, &args.output_dir)?;
    if cfg!(feature = "live_svg") && !matches!(config.algorithm, Algorithm::Sparrow) {
        fs::create_dir_all(LIVE_DIR)?;
        fs::copy(
            args.output_dir.join(format!("final_{name}.svg")),
            Path::new(LIVE_DIR).join(".live_solution.svg"),
        )
        .context("could not update final solution viewer")?;
    }
    info!(
        "[MAIN] finished {}: width {:.3}, density {:.3}%",
        config.algorithm,
        result.output.solution.strip_width,
        result.output.solution.density * 100.0
    );
    Ok(())
}
