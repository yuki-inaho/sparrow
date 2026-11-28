use super::dashboard::{Dashboard, DashboardUpdate, SearchBudget};
use super::logging::LogEntry;
use anyhow::{Context, Result, anyhow};
use crossterm::event::{self, Event, KeyCode, KeyEventKind, KeyModifiers};
use jagua_rs::Instant as CdeInstant;
use jagua_rs::probs::spp::entities::SPSolution;
use jagua_rs::probs::spp::io::ext_repr::{ExtSPInstance, ExtSPSolution};
use ratatui::DefaultTerminal;
use sparrow::paper::Progress;
use sparrow::solver::{Algorithm, RunResult, SolverConfig, safe_name, solve, write_result};
use sparrow::util::listener::{
    OptimizationPhase, ReportType, SeparationProgress, SeparationResult, SolutionListener,
};
use sparrow::util::svg_exporter::SvgExporter;
use sparrow::util::terminator::Terminator;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{self, Receiver, Sender};
use std::thread::{self, JoinHandle};
use std::time::{Duration, Instant};

const LIVE_SVG_PATH: &str = "data/live/.live_solution.svg";
const FRAME_INTERVAL: Duration = Duration::from_millis(100);
const SNAPSHOT_INTERVAL: Duration = Duration::from_millis(100);

pub(super) fn run(
    instance: ExtSPInstance,
    initial: Option<ExtSPSolution>,
    config: SolverConfig,
    logs: Receiver<LogEntry>,
    budget: SearchBudget,
    output_dir: PathBuf,
) -> Result<RunResult> {
    let algorithm = config.algorithm;
    let mode = config.paper.candidate_mode;
    // Initialize the terminal before starting any background work.
    super::terminal::run(|terminal| {
        let signals = TuiSignals::new();
        let (updates_tx, updates_rx) = mpsc::channel();
        let mut worker = start_optimizer(instance, initial, config, signals.clone(), updates_tx)?;
        let mut dashboard = Dashboard::new(budget);
        dashboard.set_algorithm(algorithm, mode);
        run_dashboard(
            terminal,
            &mut dashboard,
            updates_rx,
            logs,
            &mut worker,
            algorithm,
            &output_dir,
        )
    })
}

/// Owns the worker until it has been joined, including on rendering/I/O errors.
struct OptimizerWorker {
    handle: Option<JoinHandle<Result<RunResult>>>,
    signals: TuiSignals,
}

impl OptimizerWorker {
    fn is_finished(&self) -> bool {
        self.handle.as_ref().is_some_and(JoinHandle::is_finished)
    }

    fn finish(&mut self) -> Result<RunResult> {
        self.handle
            .take()
            .ok_or_else(|| anyhow!("optimizer result already collected"))?
            .join()
            .map_err(|_| anyhow!("optimizer thread panicked"))?
    }
}

impl Drop for OptimizerWorker {
    fn drop(&mut self) {
        if let Some(handle) = self.handle.take() {
            self.signals.request_quit();
            let _ = handle.join();
        }
    }
}

fn start_optimizer(
    instance: ExtSPInstance,
    initial: Option<ExtSPSolution>,
    config: SolverConfig,
    signals: TuiSignals,
    updates: Sender<DashboardUpdate>,
) -> Result<OptimizerWorker> {
    let worker_signals = signals.clone();
    let handle = thread::Builder::new()
        .name("optimizer".into())
        .spawn(move || {
            solve(
                &instance,
                initial.as_ref(),
                &config,
                &mut TuiListener::new(updates),
                &mut TuiTerminator::new(worker_signals),
            )
        })
        .context("failed to start optimizer thread")?;
    Ok(OptimizerWorker {
        handle: Some(handle),
        signals,
    })
}

fn run_dashboard(
    terminal: &mut DefaultTerminal,
    dashboard: &mut Dashboard,
    updates: Receiver<DashboardUpdate>,
    logs: Receiver<LogEntry>,
    worker: &mut OptimizerWorker,
    algorithm: Algorithm,
    output_dir: &Path,
) -> Result<RunResult> {
    let mut result = None;
    loop {
        for log in logs.try_iter() {
            dashboard.push_log(log);
        }
        for update in updates.try_iter() {
            dashboard.apply(update);
        }
        if worker.is_finished() {
            let completed = worker.finish()?;
            write_result(&completed, output_dir)?;
            if !matches!(algorithm, Algorithm::Sparrow) {
                let source = output_dir.join(format!(
                    "final_{}.svg",
                    safe_name(&completed.output.instance.name)
                ));
                if let Some(parent) = Path::new(LIVE_SVG_PATH).parent() {
                    std::fs::create_dir_all(parent)?;
                }
                std::fs::copy(source, LIVE_SVG_PATH)
                    .context("could not update final solution viewer")?;
            }
            dashboard.apply(DashboardUpdate::Solution {
                report: ReportType::Final,
                width: completed.output.solution.strip_width,
                density: completed.output.solution.density * 100.0,
            });
            result = Some(completed);
            dashboard.finish();
        }
        terminal.draw(|frame| dashboard.render(frame))?;
        if dashboard.quit_requested()
            && let Some(result) = result.take()
        {
            return Ok(result);
        }
        if event::poll(FRAME_INTERVAL)?
            && let Event::Key(key) = event::read()?
            && key.kind == KeyEventKind::Press
        {
            match key.code {
                KeyCode::Esc | KeyCode::Char('q') => {
                    dashboard.request_quit();
                    worker.signals.request_quit();
                }
                KeyCode::Char('c') if key.modifiers.contains(KeyModifiers::CONTROL) => {
                    if matches!(algorithm, Algorithm::Sparrow) && result.is_none() {
                        worker.signals.interrupt_phase();
                    } else {
                        dashboard.request_quit();
                        worker.signals.request_quit();
                    }
                }
                KeyCode::Up => dashboard.scroll_logs_up(1),
                KeyCode::Down => dashboard.scroll_logs_down(1),
                KeyCode::PageUp => dashboard.scroll_logs_up(10),
                KeyCode::PageDown => dashboard.scroll_logs_down(10),
                KeyCode::Home => dashboard.scroll_logs_up(usize::MAX),
                KeyCode::End => dashboard.show_latest_log(),
                _ => {}
            }
        }
    }
}

struct TuiListener {
    updates: Sender<DashboardUpdate>,
    live_svg: SvgExporter,
    last_snapshot: Option<Instant>,
}

impl TuiListener {
    fn new(updates: Sender<DashboardUpdate>) -> Self {
        Self {
            updates,
            live_svg: SvgExporter::new(None, None, Some(LIVE_SVG_PATH.to_owned())),
            last_snapshot: None,
        }
    }
}

impl SolutionListener for TuiListener {
    fn report(&mut self, report: ReportType, solution: &SPSolution) {
        let now = Instant::now();
        if report != ReportType::Final
            && self
                .last_snapshot
                .is_some_and(|last| now.duration_since(last) < SNAPSHOT_INTERVAL)
        {
            return;
        }
        self.live_svg.report(report.clone(), solution);
        self.last_snapshot = Some(now);
        let _ = self.updates.send(DashboardUpdate::Solution {
            report,
            width: solution.strip_width(),
            density: solution.density() * 100.0,
        });
    }

    fn report_phase(&mut self, phase: OptimizationPhase) {
        let _ = self.updates.send(DashboardUpdate::Phase(phase));
    }

    fn report_separation_progress(&mut self, progress: SeparationProgress) {
        let _ = self.updates.send(DashboardUpdate::Separation(progress));
    }

    fn report_separation_result(&mut self, result: SeparationResult) {
        let _ = self.updates.send(DashboardUpdate::SeparationResult(result));
    }

    fn report_compression_progress(&mut self, shrink_step: f32) {
        let _ = self.updates.send(DashboardUpdate::Compression(shrink_step));
    }

    fn report_paper_progress(&mut self, progress: &Progress) {
        let _ = self
            .updates
            .send(DashboardUpdate::PaperProgress(progress.clone()));
    }
}

struct TuiTerminator {
    timeout: Option<CdeInstant>,
    signals: TuiSignals,
}

impl TuiTerminator {
    fn new(signals: TuiSignals) -> Self {
        Self {
            timeout: None,
            signals,
        }
    }
}

impl Terminator for TuiTerminator {
    fn kill(&self) -> bool {
        self.signals.quit.load(Ordering::Relaxed)
            || self.signals.interrupt_phase.load(Ordering::Relaxed)
            || self
                .timeout
                .is_some_and(|timeout| CdeInstant::now() > timeout)
    }

    fn new_timeout(&mut self, timeout: Duration) {
        self.signals.interrupt_phase.store(false, Ordering::Relaxed);
        self.timeout = Some(CdeInstant::now() + timeout);
    }

    fn timeout_at(&self) -> Option<CdeInstant> {
        self.timeout
    }
}

#[derive(Clone)]
struct TuiSignals {
    quit: Arc<AtomicBool>,
    interrupt_phase: Arc<AtomicBool>,
}

impl TuiSignals {
    fn new() -> Self {
        Self {
            quit: Arc::new(AtomicBool::new(false)),
            interrupt_phase: Arc::new(AtomicBool::new(false)),
        }
    }
    fn request_quit(&self) {
        self.quit.store(true, Ordering::Relaxed);
    }
    fn interrupt_phase(&self) {
        self.interrupt_phase.store(true, Ordering::Relaxed);
    }
}

#[cfg(test)]
mod tests;
