//! Keyboard selection is separate from execution and produces ordinary CLI state.

use crate::args::MainCli;
use anyhow::Result;
use crossterm::event::{self, Event, KeyCode, KeyEventKind, KeyModifiers};
use ratatui::Frame;
use ratatui::layout::{Constraint, Layout};
use ratatui::style::{Color, Modifier, Style};
use ratatui::text::{Line, Span};
use ratatui::widgets::{Block, Paragraph};
use sparrow::paper::CandidateMode;
use sparrow::solver::Algorithm;
use std::time::Duration;

const ALGORITHMS: [Algorithm; 3] = [Algorithm::Sparrow, Algorithm::Fits, Algorithm::Gcdh];
const MODES: [CandidateMode; 3] = [
    CandidateMode::Paper,
    CandidateMode::Exact,
    CandidateMode::Full,
];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SelectionAction {
    Continue,
    Start,
    Cancel,
}

struct Selection {
    algorithm: usize,
    mode: usize,
    focus_mode: bool,
}

impl Selection {
    fn from_args(args: &MainCli) -> Self {
        let algorithm = match args.algorithm {
            Algorithm::Sparrow => 0,
            Algorithm::Fits => 1,
            Algorithm::Gcdh => 2,
        };
        let mode = match args.candidate_mode.unwrap_or_default() {
            CandidateMode::Paper => 0,
            CandidateMode::Exact => 1,
            CandidateMode::Full => 2,
        };
        Self {
            algorithm,
            mode,
            focus_mode: false,
        }
    }

    fn key(&mut self, code: KeyCode, control: bool) -> SelectionAction {
        match code {
            KeyCode::Esc | KeyCode::Char('q') => return SelectionAction::Cancel,
            KeyCode::Char('c') if control => return SelectionAction::Cancel,
            KeyCode::Enter => return SelectionAction::Start,
            KeyCode::Tab | KeyCode::BackTab if self.algorithm == 2 => {
                self.focus_mode = !self.focus_mode
            }
            KeyCode::Left | KeyCode::Up => self.cycle(false),
            KeyCode::Right | KeyCode::Down => self.cycle(true),
            _ => {}
        }
        SelectionAction::Continue
    }

    fn cycle(&mut self, forward: bool) {
        let index = if self.focus_mode && self.algorithm == 2 {
            &mut self.mode
        } else {
            &mut self.algorithm
        };
        *index = (*index + if forward { 1 } else { 2 }) % 3;
        if self.algorithm != 2 {
            self.focus_mode = false;
        }
    }

    fn apply(&self, args: &mut MainCli) {
        args.algorithm = ALGORITHMS[self.algorithm];
        if self.algorithm == 2 {
            args.candidate_mode = Some(MODES[self.mode]);
        }
        // A candidate mode explicitly supplied on the CLI remains visible to
        // validation if a non-GCDH algorithm was selected. Never discard it.
    }

    fn render(&self, frame: &mut Frame) {
        let [title, algorithms, modes, explanation, help] = Layout::vertical([
            Constraint::Length(3),
            Constraint::Length(5),
            Constraint::Length(5),
            Constraint::Min(3),
            Constraint::Length(2),
        ])
        .areas(frame.area());
        frame.render_widget(
            Paragraph::new("Choose a packing algorithm before starting the search")
                .block(Block::bordered().title(" Sparrow — algorithm selection ")),
            title,
        );
        let algorithm_lines = ALGORITHMS
            .iter()
            .enumerate()
            .map(|(index, algorithm)| {
                let label = match algorithm {
                    Algorithm::Sparrow => "sparrow — existing exploration and compression",
                    Algorithm::Fits => "fits — continuous polygon guided local search",
                    Algorithm::Gcdh => "gcdh — raster guided coordinate descent",
                };
                selection_line(label, index == self.algorithm)
            })
            .collect::<Vec<_>>();
        frame.render_widget(
            Paragraph::new(algorithm_lines).block(
                Block::bordered()
                    .title(" Algorithm ")
                    .border_style(focus_style(!self.focus_mode)),
            ),
            algorithms,
        );
        let mode_lines = if self.algorithm == 2 {
            MODES
                .iter()
                .enumerate()
                .map(|(index, mode)| {
                    let label = match mode {
                        CandidateMode::Paper => "paper — corner and scanline candidates",
                        CandidateMode::Exact => "exact — additional slope-change candidates",
                        CandidateMode::Full => "full — every integer coordinate",
                    };
                    selection_line(label, index == self.mode)
                })
                .collect::<Vec<_>>()
        } else {
            vec![Line::from("Candidate mode applies only to GCDH.")]
        };
        frame.render_widget(
            Paragraph::new(mode_lines).block(
                Block::bordered()
                    .title(" GCDH candidate mode ")
                    .border_style(focus_style(self.focus_mode)),
            ),
            modes,
        );
        frame.render_widget(Paragraph::new("The selected algorithm uses the input, time limit and settings from the command line.\nFITS/GCDH run with one worker. Incompatible options produce an explicit error."), explanation);
        frame.render_widget(Paragraph::new("↑/↓ or ←/→: change   Tab: algorithm / mode   Enter: start   q / Esc / Ctrl-C: cancel")
            .style(Style::default().fg(Color::LightCyan)), help);
    }
}

fn selection_line(label: &'static str, selected: bool) -> Line<'static> {
    Line::from(vec![
        Span::raw(if selected { "› " } else { "  " }),
        Span::styled(
            label,
            if selected {
                Style::default()
                    .fg(Color::LightGreen)
                    .add_modifier(Modifier::BOLD)
            } else {
                Style::default()
            },
        ),
    ])
}

fn focus_style(focused: bool) -> Style {
    Style::default().fg(if focused {
        Color::LightGreen
    } else {
        Color::DarkGray
    })
}

/// Returns false on cancellation. No optimizer thread is started by this screen.
pub(super) fn choose(args: &mut MainCli) -> Result<bool> {
    let mut selection = Selection::from_args(args);
    let confirmed = super::terminal::run(|terminal| -> Result<bool> {
        loop {
            terminal.draw(|frame| selection.render(frame))?;
            if event::poll(Duration::from_millis(100))?
                && let Event::Key(key) = event::read()?
                && key.kind == KeyEventKind::Press
            {
                match selection.key(key.code, key.modifiers.contains(KeyModifiers::CONTROL)) {
                    SelectionAction::Continue => {}
                    SelectionAction::Start => return Ok(true),
                    SelectionAction::Cancel => return Ok(false),
                }
            }
        }
    })?;
    if confirmed {
        selection.apply(args);
    }
    Ok(confirmed)
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::Parser;

    fn args() -> MainCli {
        MainCli::try_parse_from(["sparrow", "-i", "test.json", "--select"]).unwrap()
    }

    #[test]
    fn keyboard_selection_reaches_solver_configuration() {
        let mut args = args();
        let mut selection = Selection::from_args(&args);
        selection.key(KeyCode::Down, false);
        selection.key(KeyCode::Down, false);
        selection.key(KeyCode::Tab, false);
        selection.key(KeyCode::Down, false);
        assert_eq!(selection.key(KeyCode::Enter, false), SelectionAction::Start);
        selection.apply(&mut args);
        let config = args.configure().unwrap();
        assert!(matches!(config.algorithm, Algorithm::Gcdh));
        assert_eq!(config.paper.candidate_mode, CandidateMode::Exact);
    }

    #[test]
    fn selection_wraps_and_mode_focus_is_only_available_for_gcdh() {
        let mut selection = Selection::from_args(&args());
        selection.key(KeyCode::Tab, false);
        assert!(!selection.focus_mode);
        selection.key(KeyCode::Up, false);
        assert_eq!(selection.algorithm, 2);
        selection.key(KeyCode::Tab, false);
        selection.key(KeyCode::Up, false);
        assert_eq!(selection.mode, 2);
        selection.key(KeyCode::Tab, false);
        selection.key(KeyCode::Down, false);
        assert_eq!(selection.algorithm, 0);
        assert!(!selection.focus_mode);
    }

    #[test]
    fn cancellation_does_not_change_arguments() {
        let args = args();
        let mut selection = Selection::from_args(&args);
        selection.key(KeyCode::Down, false);
        for (code, control) in [
            (KeyCode::Esc, false),
            (KeyCode::Char('q'), false),
            (KeyCode::Char('c'), true),
        ] {
            assert_eq!(selection.key(code, control), SelectionAction::Cancel);
        }
        assert!(matches!(args.algorithm, Algorithm::Sparrow));
    }

    #[test]
    fn explicit_incompatible_cli_mode_is_not_silently_removed() {
        let mut args = MainCli::try_parse_from([
            "sparrow",
            "-i",
            "test.json",
            "--select",
            "--algorithm",
            "gcdh",
            "--candidate-mode",
            "full",
        ])
        .unwrap();
        let mut selection = Selection::from_args(&args);
        selection.key(KeyCode::Up, false);
        selection.apply(&mut args);
        assert!(args.configure().is_err());
    }
}
