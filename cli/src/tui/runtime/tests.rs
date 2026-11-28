use super::*;

#[test]
fn phase_interrupt_resets_but_quit_does_not() {
    let signals = TuiSignals::new();
    signals.interrupt_phase();
    let mut terminator = TuiTerminator::new(signals.clone());

    assert!(terminator.kill());
    terminator.new_timeout(Duration::from_secs(1));
    assert!(!terminator.kill());

    signals.request_quit();
    terminator.new_timeout(Duration::from_secs(1));
    assert!(terminator.kill());
}

#[test]
fn worker_guard_cancels_and_joins_on_early_exit() {
    let signals = TuiSignals::new();
    let worker_signals = signals.clone();
    let joined = Arc::new(AtomicBool::new(false));
    let worker_joined = joined.clone();
    let handle = thread::spawn(move || {
        while !worker_signals.quit.load(Ordering::Relaxed) {
            thread::yield_now();
        }
        worker_joined.store(true, Ordering::Relaxed);
        Err(anyhow!("cancelled test worker"))
    });
    drop(OptimizerWorker {
        handle: Some(handle),
        signals,
    });
    assert!(joined.load(Ordering::Relaxed));
}
