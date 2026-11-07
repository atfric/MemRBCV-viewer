//! Linux (X11) window layer of the viewer: a framebuffer window (minifb) showing the image of
//! [crate::ui::View], translating mouse / keyboard input into its events. Clipboard via wl-copy / xclip / xsel,
//! file dialog via zenity / kdialog when installed. All viewer logic and drawing is in ui.rs.

use crate::ui::{Button, Key, Mods, Notify, Resp, View};
use crate::{Doc, Field};
use minifb::{Key as K, KeyRepeat, MouseButton, MouseMode, Window, WindowOptions};
use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::sync::{mpsc, Arc, Mutex};
use std::time::{Duration, Instant};

/// copy text to the clipboard with the first available tool (Wayland or X11)
fn copy_to_clipboard(text: &str) -> bool {
    let tools: [(&str, &[&str]); 3] = [("wl-copy", &[]), ("xclip", &["-selection", "clipboard"]), ("xsel", &["--clipboard", "--input"])];
    for (cmd, args) in tools {
        if let Ok(mut ch) = Command::new(cmd).args(args).stdin(Stdio::piped()).stdout(Stdio::null()).stderr(Stdio::null()).spawn() {
            if let Some(mut si) = ch.stdin.take() {
                let _ = si.write_all(text.as_bytes());
            }
            // xclip / xsel stay alive to serve the selection: do not wait
            std::thread::spawn(move || {
                let _ = ch.wait();
            });
            return true;
        }
    }
    false
}

/// file dialog with zenity or kdialog (None if cancelled or no tool installed)
pub fn pick_file() -> Option<PathBuf> {
    let out = Command::new("zenity")
        .args(["--file-selection", "--title=Open MemRBC shape file", "--file-filter=MemRBC shape files | *.qs2 *.qdata *.rds *.RData *.rda *.rdat", "--file-filter=All files | *"])
        .output()
        .or_else(|_| Command::new("kdialog").args(["--getopenfilename", ".", "*.qs2 *.qdata *.rds *.RData *.rda *.rdat|MemRBC shape files"]).output())
        .ok()?;
    let s = String::from_utf8_lossy(&out.stdout).trim().to_string();
    if out.status.success() && !s.is_empty() {
        Some(PathBuf::from(s))
    } else {
        None
    }
}

pub fn message_box(title: &str, text: &str) {
    eprintln!("{title}: {text}");
    let _ = Command::new("zenity").args(["--error", &format!("--title={title}"), &format!("--text={text}")]).stdout(Stdio::null()).stderr(Stdio::null()).status();
}

fn map_key(k: K) -> Option<Key> {
    Some(match k {
        K::Left => Key::Left,
        K::Right => Key::Right,
        K::Up => Key::Up,
        K::Down => Key::Down,
        K::PageUp => Key::PageUp,
        K::PageDown => Key::PageDown,
        K::Home => Key::Home,
        K::End => Key::End,
        K::Space => Key::Space,
        K::Equal | K::NumPadPlus => Key::Plus,
        K::Minus | K::NumPadMinus => Key::Minus,
        K::Escape => Key::Escape,
        K::A => Key::Char('A'),
        K::B => Key::Char('B'),
        K::C => Key::Char('C'),
        K::D => Key::Char('D'),
        K::E => Key::Char('E'),
        K::F => Key::Char('F'),
        K::G => Key::Char('G'),
        K::H => Key::Char('H'),
        K::I => Key::Char('I'),
        K::J => Key::Char('J'),
        K::K => Key::Char('K'),
        K::L => Key::Char('L'),
        K::M => Key::Char('M'),
        K::N => Key::Char('N'),
        K::O => Key::Char('O'),
        K::P => Key::Char('P'),
        K::Q => Key::Char('Q'),
        K::R => Key::Char('R'),
        K::S => Key::Char('S'),
        K::T => Key::Char('T'),
        K::U => Key::Char('U'),
        K::V => Key::Char('V'),
        K::W => Key::Char('W'),
        K::X => Key::Char('X'),
        K::Y => Key::Char('Y'),
        K::Z => Key::Char('Z'),
        _ => return None,
    })
}

/// top-level viewer window (blocks until it is closed)
pub fn run_window(doc: Option<Arc<Doc>>, field: Field, shape: usize, theta: f64, phi: f64, path: Option<PathBuf>, quantity: usize) {
    let docr = doc.ok_or_else(|| "no file -- press O to open one".to_string());
    let mut v = View::new(docr, field, shape, theta, phi, path, true);
    v.quantity = quantity.min(crate::ui::QUANTITIES.len() - 1);
    let mut win = match Window::new(&v.title(), 1000, 800, WindowOptions { resize: true, ..WindowOptions::default() }) {
        Ok(w) => w,
        Err(e) => {
            eprintln!("cannot open a window ({e}); is DISPLAY set? use --no-window or --png");
            return;
        }
    };
    win.set_target_fps(60);
    let (tx, rx) = mpsc::channel::<Notify>();
    let tx = Mutex::new(tx);
    v.start(Arc::new(move |n| {
        let _ = tx.lock().unwrap().send(n);
    }));

    let mut dirty = true;
    let mut size = (0usize, 0usize);
    let mut prev = (false, false, false);
    let mut last_pos = (-1i32, -1i32);
    let mut last_left: Option<(Instant, i32, i32)> = None;
    let mut last_tick = Instant::now();
    let mut buf: Vec<u32> = Vec::new();

    while win.is_open() {
        let mut resps: Vec<Resp> = Vec::new();
        let m = Mods { shift: win.is_key_down(K::LeftShift) || win.is_key_down(K::RightShift), ctrl: win.is_key_down(K::LeftCtrl) || win.is_key_down(K::RightCtrl) };
        // mouse
        let (mx, my) = win.get_mouse_pos(MouseMode::Pass).map(|(x, y)| (x as i32, y as i32)).unwrap_or(last_pos);
        let cur = (win.get_mouse_down(MouseButton::Left), win.get_mouse_down(MouseButton::Middle), win.get_mouse_down(MouseButton::Right));
        if cur.0 && !prev.0 {
            let dbl = last_left.map_or(false, |(t, x, y)| t.elapsed() < Duration::from_millis(400) && (x - mx).abs() + (y - my).abs() < 6);
            if dbl {
                resps.push(v.double_click());
                last_left = None;
            } else {
                resps.push(v.mouse_down(Button::Left, mx, my, m));
                last_left = Some((Instant::now(), mx, my));
            }
        }
        if cur.1 && !prev.1 {
            resps.push(v.mouse_down(Button::Middle, mx, my, m));
        }
        if cur.2 && !prev.2 {
            resps.push(v.mouse_down(Button::Right, mx, my, m));
        }
        if (prev.0 && !cur.0) || (prev.1 && !cur.1) || (prev.2 && !cur.2) {
            resps.push(v.mouse_up());
            // a remaining button continues the drag from here
            if cur.0 {
                resps.push(v.mouse_down(Button::Left, mx, my, m));
            } else if cur.1 || cur.2 {
                resps.push(v.mouse_down(if cur.1 { Button::Middle } else { Button::Right }, mx, my, m));
            }
        }
        if (mx, my) != last_pos && (cur.0 || cur.1 || cur.2) {
            resps.push(v.mouse_move(mx, my, cur.0, cur.1));
        }
        prev = cur;
        last_pos = (mx, my);
        if let Some((_, dy)) = win.get_scroll_wheel() {
            if dy != 0.0 {
                resps.push(v.wheel(dy.signum() as f64));
            }
        }
        // keys
        for k in win.get_keys_pressed(KeyRepeat::Yes) {
            if let Some(key) = map_key(k) {
                resps.push(v.key(key, m));
            }
        }
        // background notifications
        while let Ok(n) = rx.try_recv() {
            resps.push(v.notify(n));
        }
        if v.playing() && last_tick.elapsed() >= Duration::from_millis(crate::ui::PLAY_MS) {
            last_tick = Instant::now();
            resps.push(v.tick());
        }
        let mut quit = false;
        for r in resps {
            dirty |= r.redraw;
            if r.title {
                win.set_title(&v.title());
            }
            if let Some(t) = &r.copy {
                if !copy_to_clipboard(t) {
                    println!("{t}\n(no clipboard tool found: install xclip or wl-clipboard)");
                }
            }
            if r.open_dialog {
                match pick_file() {
                    Some(p) => {
                        let r2 = v.open_path(p);
                        dirty |= r2.redraw;
                        win.set_title(&v.title());
                    }
                    None => {}
                }
            }
            quit |= r.close;
        }
        if quit {
            break;
        }
        let (w, h) = win.get_size();
        if (w, h) != size {
            size = (w, h);
            dirty = true;
        }
        if dirty && w > 0 && h > 0 {
            let img = v.paint(w, h);
            buf = img.px;
            dirty = false;
        }
        if buf.len() == w * h && w > 0 {
            let _ = win.update_with_buffer(&buf, w, h);
        } else {
            win.update();
        }
    }
}
