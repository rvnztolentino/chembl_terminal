//! The full-screen explorer behind `chembl tui`.
//!
//! [`state`] holds what is shown and reacts to keys, [`view`] draws it, and
//! this module joins them to a real terminal. Loading is handed in as a
//! closure and runs on its own thread, so quitting works at any moment, even
//! while ChEMBL takes a minute to answer.

pub mod state;
pub mod view;

use std::io;
use std::sync::mpsc::{self, Receiver, TryRecvError};
use std::thread;
use std::time::{Duration, Instant};

use ratatui::DefaultTerminal;
use ratatui::crossterm::event::{self, Event, KeyCode, KeyEvent, KeyModifiers};

use crate::analysis::Filters;
use crate::app::{AppError, Loaded};
use state::Explorer;

/// How often the loading screen updates its clock and checks for news.
const TICK: Duration = Duration::from_millis(100);

/// How a session ended.
#[derive(Debug)]
pub enum Outcome {
    Quit,
    /// Loading failed. The terminal is already back to normal, so the caller
    /// can report this the way it reports any other error.
    LoadFailed(AppError),
}

enum News {
    Progress(String),
    Finished(Box<Result<Loaded, AppError>>),
}

/// Take over the terminal, load `query` with `load`, and explore the result.
///
/// `load` receives a callback for progress messages. The terminal is restored
/// however this returns, including on a panic.
pub fn run<L>(query: &str, filters: Filters, load: L) -> io::Result<Outcome>
where
    L: FnOnce(&mut dyn FnMut(&str)) -> Result<Loaded, AppError> + Send + 'static,
{
    let mut terminal = ratatui::try_init()?;
    let outcome = session(&mut terminal, query, filters, load);
    ratatui::restore();
    outcome
}

fn session<L>(
    terminal: &mut DefaultTerminal,
    query: &str,
    filters: Filters,
    load: L,
) -> io::Result<Outcome>
where
    L: FnOnce(&mut dyn FnMut(&str)) -> Result<Loaded, AppError> + Send + 'static,
{
    let (sender, news) = mpsc::channel();
    // Never joined: if the user quits first, the process simply ends.
    thread::spawn(move || {
        let progress = sender.clone();
        let result = load(&mut |message: &str| {
            let _ = progress.send(News::Progress(message.trim().to_string()));
        });
        let _ = sender.send(News::Finished(Box::new(result)));
    });

    let loaded = match wait_for_records(terminal, query, &news)? {
        None => return Ok(Outcome::Quit),
        Some(Err(error)) => return Ok(Outcome::LoadFailed(error)),
        Some(Ok(loaded)) => loaded,
    };

    let mut explorer = Explorer::new(loaded, filters);
    while !explorer.quit {
        terminal.draw(|frame| view::draw(frame, &mut explorer))?;
        // Other events, such as a resize, still lead to a redraw.
        if let Event::Key(key) = event::read()?
            && !key.is_release()
        {
            explorer.handle_key(key);
        }
    }
    Ok(Outcome::Quit)
}

/// Show progress until loading ends. `None` means the user quit.
fn wait_for_records(
    terminal: &mut DefaultTerminal,
    query: &str,
    news: &Receiver<News>,
) -> io::Result<Option<Result<Loaded, AppError>>> {
    let started = Instant::now();
    let mut message = "starting…".to_string();
    loop {
        loop {
            match news.try_recv() {
                Ok(News::Progress(text)) => message = text,
                Ok(News::Finished(result)) => return Ok(Some(*result)),
                Err(TryRecvError::Empty) => break,
                Err(TryRecvError::Disconnected) => {
                    return Err(io::Error::other("loading stopped unexpectedly"));
                }
            }
        }
        terminal.draw(|frame| view::draw_loading(frame, query, &message, started.elapsed()))?;
        if event::poll(TICK)?
            && let Event::Key(key) = event::read()?
            && !key.is_release()
            && asks_to_quit(key)
        {
            return Ok(None);
        }
    }
}

fn asks_to_quit(key: KeyEvent) -> bool {
    match key.code {
        KeyCode::Char('c') => key.modifiers.contains(KeyModifiers::CONTROL),
        KeyCode::Char('q') | KeyCode::Esc => true,
        _ => false,
    }
}
