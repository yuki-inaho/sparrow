//! Terminal setup and restoration shared by selection and progress screens.

use anyhow::{Context, Result, ensure};
use ratatui::DefaultTerminal;
use std::io::{self, IsTerminal};

struct RestoreTerminal;

impl Drop for RestoreTerminal {
    fn drop(&mut self) {
        ratatui::restore();
    }
}

pub(super) fn run<T>(action: impl FnOnce(&mut DefaultTerminal) -> Result<T>) -> Result<T> {
    ensure!(
        io::stdin().is_terminal() && io::stdout().is_terminal(),
        "terminal UI requires interactive stdin and stdout; build without the tui feature for unattended CLI use"
    );
    // The guard also restores a partially initialized terminal on an I/O error.
    let _restore = RestoreTerminal;
    let mut terminal = ratatui::try_init().context("could not initialize terminal UI")?;
    action(&mut terminal)
}
