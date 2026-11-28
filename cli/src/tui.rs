mod dashboard;
mod logging;
mod runtime;
mod selection;
mod terminal;

use crate::args::MainCli;
use anyhow::Result;
use clap::Parser;
use dashboard::SearchBudget;
use sparrow::consts::{LOG_LEVEL_FILTER_DEBUG, LOG_LEVEL_FILTER_RELEASE};
use sparrow::solver::safe_name;
use sparrow::util::io;
use std::fs;
use std::path::Path;

pub fn run() -> Result<()> {
    let mut args = MainCli::parse();
    if args.select && !selection::choose(&mut args)? {
        println!("Cancelled before starting the optimizer.");
        return Ok(());
    }
    let config = args.configure()?;
    fs::create_dir_all(&args.output_dir)?;
    let log_level = if cfg!(debug_assertions) {
        LOG_LEVEL_FILTER_DEBUG
    } else {
        LOG_LEVEL_FILTER_RELEASE
    };
    let logs = logging::init(log_level, &args.output_dir.join("log.txt"))?;
    let budget = SearchBudget::from_config(&config);
    let (ext_instance, initial) = io::read_spp_input(Path::new(&args.input))?;
    let name = safe_name(&ext_instance.name);
    let result = runtime::run(
        ext_instance,
        initial,
        config,
        logs,
        budget,
        args.output_dir.clone(),
    )?;
    println!(
        "Finished at width {:.3}, density {:.3}%\n{}\n{}\n{}",
        result.output.solution.strip_width,
        result.output.solution.density * 100.0,
        args.output_dir.join(format!("final_{name}.svg")).display(),
        args.output_dir.join(format!("final_{name}.json")).display(),
        args.output_dir
            .join(format!("final_{name}.metrics.json"))
            .display()
    );
    Ok(())
}
