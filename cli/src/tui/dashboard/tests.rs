use super::*;

fn dashboard() -> Dashboard {
    Dashboard::new(SearchBudget {
        total_duration: Duration::ZERO,
        max_attempts: None,
        shrink_range: None,
        exploration_boundary: None,
        max_outer: None,
    })
}

#[test]
fn groups_separation_attempts_by_width() {
    let mut dashboard = dashboard();
    let progress = |strip_width, iteration, min_loss| {
        DashboardUpdate::Separation(SeparationProgress {
            strip_width,
            density: 80.0,
            iteration,
            min_loss,
        })
    };

    dashboard.apply(progress(100.0, 0, 20.0));
    dashboard.apply(progress(100.0, 1, 10.0));
    assert_eq!(dashboard.attempt, 1);
    assert_eq!(dashboard.loss_remaining, Some(50.0));

    dashboard.apply(progress(100.0, 0, 15.0));
    assert_eq!(dashboard.attempt, 2);
    assert_eq!(dashboard.loss_remaining, Some(100.0));

    dashboard.apply(progress(99.0, 0, 12.0));
    assert_eq!(dashboard.attempt, 1);
}

#[test]
fn keeps_scrolled_logs_in_place_as_new_lines_arrive() {
    let mut dashboard = dashboard();
    dashboard.log_view_height = 2;
    for line in 0..4 {
        dashboard.push_log(LogEntry {
            level: Level::Info,
            message: line.to_string(),
        });
    }

    dashboard.scroll_logs_up(usize::MAX);
    assert_eq!(dashboard.log_scroll, 2);
    dashboard.push_log(LogEntry {
        level: Level::Info,
        message: "new".to_owned(),
    });
    assert_eq!(dashboard.log_scroll, 3);
    dashboard.scroll_logs_down(usize::MAX);
    assert_eq!(dashboard.log_scroll, 0);
}

#[test]
fn wraps_log_lines_to_the_view_width() {
    assert_eq!(
        wrapped_log_lines("abcdefgh", 3).collect::<Vec<_>>(),
        vec!["abc", "def", "gh"]
    );
    assert_eq!(wrapped_log_lines("", 3).collect::<Vec<_>>(), vec![""]);
}

#[test]
fn paper_progress_displays_selected_mode_and_feasible_incumbent() {
    let config = SolverConfig {
        algorithm: Algorithm::Gcdh,
        paper: sparrow::paper::Config {
            max_outer: 8,
            candidate_mode: CandidateMode::Exact,
            time_limit: Some(Duration::from_secs(3)),
            ..Default::default()
        },
        ..Default::default()
    };
    let mut dashboard = Dashboard::new(SearchBudget::from_config(&config));
    dashboard.set_algorithm(config.algorithm, config.paper.candidate_mode);
    dashboard.apply(DashboardUpdate::PaperProgress(Progress {
        method: sparrow::paper::Method::Gcdh,
        iteration: 3,
        length: 25.0,
        density: 0.75,
        elapsed_seconds: 0.5,
    }));
    assert_eq!(dashboard.algorithm_label, "gcdh / exact");
    assert_eq!(dashboard.phase, "guided search");
    assert_eq!(dashboard.iteration, 3);
    assert_eq!(dashboard.width, Some(25.0));
    assert_eq!(dashboard.density, Some(75.0));
    assert_eq!(dashboard.budget.max_outer, Some(8));
    assert_eq!(dashboard.loss_remaining, Some(0.0));
}

#[test]
fn paper_dashboard_renders_algorithm_mode_and_outer_budget() {
    let config = SolverConfig {
        algorithm: Algorithm::Gcdh,
        ..Default::default()
    };
    let mut dashboard = Dashboard::new(SearchBudget::from_config(&config));
    dashboard.set_algorithm(Algorithm::Gcdh, CandidateMode::Full);
    dashboard.apply(DashboardUpdate::PaperProgress(Progress {
        method: sparrow::paper::Method::Gcdh,
        iteration: 1,
        length: 10.0,
        density: 0.5,
        elapsed_seconds: 0.1,
    }));
    let backend = ratatui::backend::TestBackend::new(130, 24);
    let mut terminal = ratatui::Terminal::new(backend).unwrap();
    terminal.draw(|frame| dashboard.render(frame)).unwrap();
    let text: String = terminal
        .backend()
        .buffer()
        .content()
        .iter()
        .map(|cell| cell.symbol())
        .collect();
    assert!(text.contains("gcdh / full"));
    assert!(text.contains("outer iteration"));
    assert!(text.contains("best placement feasible"));
}
