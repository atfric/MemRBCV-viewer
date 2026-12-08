//! Linux (X11) and macOS (Cocoa) window layer of the viewer: a framebuffer window (minifb) showing the image of
//! [crate::ui::View], translating mouse / keyboard input into its events. Linux: clipboard via wl-copy / xclip /
//! xsel, file dialog via zenity / kdialog when installed. macOS: clipboard via pbcopy, dialogs via osascript; the
//! Command key acts as Ctrl. All viewer logic and drawing is in ui.rs.

use crate::ui::{Button, Key, Mods, Notify, Resp, View};
use crate::{Doc, Field};
use minifb::{InputCallback, Key as K, MouseButton, MouseMode, Window, WindowOptions};
use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::sync::{mpsc, Arc, Mutex};
use std::time::{Duration, Instant};

/// copy text to the clipboard with the first available tool (Wayland or X11)
fn copy_to_clipboard(text: &str) -> bool {
    let tools: [(&str, &[&str]); 4] = [("pbcopy", &[]), ("wl-copy", &[]), ("xclip", &["-selection", "clipboard"]), ("xsel", &["--clipboard", "--input"])];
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

/// macOS: the Command key works as Ctrl (Cmd+Z undo, Cmd+Q quit, ...)
const CMD_AS_CTRL: bool = cfg!(target_os = "macos");

/// every key press / release in order (a quick tap between two frames is not lost, as it would be with
/// sampling the key state per frame)
struct KeyQueue(Arc<Mutex<Vec<(K, bool)>>>);

impl InputCallback for KeyQueue {
    fn add_char(&mut self, _uni_char: u32) {}
    fn set_key_state(&mut self, key: K, state: bool) {
        self.0.lock().unwrap().push((key, state));
    }
}

/// file dialog of macOS (AppleScript "choose file"; None if cancelled)
#[cfg(target_os = "macos")]
pub fn pick_file() -> Option<PathBuf> {
    let out = Command::new("osascript").args(["-e", "POSIX path of (choose file with prompt \"Open MemRBC shape file\" of type {\"qs2\", \"qdata\", \"rds\", \"RData\", \"rda\", \"rdat\", \"public.data\"})"]).output().ok()?;
    let s = String::from_utf8_lossy(&out.stdout).trim().to_string();
    if out.status.success() && !s.is_empty() {
        Some(PathBuf::from(s))
    } else {
        None
    }
}

/// file dialog with zenity or kdialog (None if cancelled or no tool installed)
#[cfg(not(target_os = "macos"))]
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
    #[cfg(target_os = "macos")]
    {
        // title and text are passed as arguments of the script (argv), never pasted into its source
        let _ = Command::new("osascript")
            .args(["-e", "on run argv", "-e", "display alert (item 1 of argv) message (item 2 of argv) as critical", "-e", "end run", title, text])
            .stdout(Stdio::null())
            .stderr(Stdio::null())
            .status();
        return;
    }
    #[allow(unreachable_code)]
    let _ = Command::new("zenity").args(["--error", "--no-markup", &format!("--title={title}"), &format!("--text={text}")]).stdout(Stdio::null()).stderr(Stdio::null()).status();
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
        K::Delete => Key::Delete,
        K::Equal | K::NumPadPlus => Key::Plus,
        K::Minus | K::NumPadMinus => Key::Minus,
        K::Escape => Key::Escape,
        K::Enter | K::NumPadEnter => Key::Enter,
        K::Backspace => Key::Backspace,
        K::Tab => Key::Tab,
        K::Period | K::NumPadDot | K::Comma => Key::Char('.'),
        K::Key0 | K::NumPad0 => Key::Char('0'),
        K::Key1 | K::NumPad1 => Key::Char('1'),
        K::Key2 | K::NumPad2 => Key::Char('2'),
        K::Key3 | K::NumPad3 => Key::Char('3'),
        K::Key4 | K::NumPad4 => Key::Char('4'),
        K::Key5 | K::NumPad5 => Key::Char('5'),
        K::Key6 | K::NumPad6 => Key::Char('6'),
        K::Key7 | K::NumPad7 => Key::Char('7'),
        K::Key8 | K::NumPad8 => Key::Char('8'),
        K::Key9 | K::NumPad9 => Key::Char('9'),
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
    #[cfg(target_os = "linux")]
    set_wm_class(&win);
    let keyq = Arc::new(Mutex::new(Vec::<(K, bool)>::new()));
    win.set_input_callback(Box::new(KeyQueue(keyq.clone())));
    let (mut shift, mut ctrl, mut alt) = (false, false, false);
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
    let mut last_push = Instant::now();

    while win.is_open() {
        let mut resps: Vec<Resp> = Vec::new();
        let m = Mods { shift: win.is_key_down(K::LeftShift) || win.is_key_down(K::RightShift), ctrl: win.is_key_down(K::LeftCtrl) || win.is_key_down(K::RightCtrl) || (CMD_AS_CTRL && (win.is_key_down(K::LeftSuper) || win.is_key_down(K::RightSuper))), alt: win.is_key_down(K::LeftAlt) || win.is_key_down(K::RightAlt) };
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
        // keys, in the order pressed (auto-repeat arrives as further presses)
        let events: Vec<(K, bool)> = std::mem::take(&mut *keyq.lock().unwrap());
        for (k, down) in events {
            match k {
                K::LeftShift | K::RightShift => shift = down,
                K::LeftCtrl | K::RightCtrl => ctrl = down,
                K::LeftSuper | K::RightSuper if CMD_AS_CTRL => ctrl = down,
                K::LeftAlt | K::RightAlt => alt = down,
                _ if down => {
                    if let Some(key) = map_key(k) {
                        resps.push(v.key(key, Mods { shift, ctrl, alt }));
                    }
                }
                _ => {}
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
        let mut fresh = false;
        if dirty && w > 0 && h > 0 {
            let img = v.paint(w, h);

            buf = img.px;
            dirty = false;
            fresh = true;
        }
        // send the frame to the X server only when it changed (and now and then, for uncovered windows): pushing
        // the full buffer 60 times a second costs CPU in the viewer and in the X server / compositor, which the
        // minimisation threads then miss
        if buf.len() == w * h && w > 0 && (fresh || last_push.elapsed() >= Duration::from_millis(250)) {
            let _ = win.update_with_buffer(&buf, w, h);
            last_push = Instant::now();
        } else {
            win.update();
        }
    }
}

/// WM_CLASS "memrbcv-view" of the window (minifb sets none): GNOME Shell and other desktops then match the window to
/// the installed memrbcv-view.desktop entry (its icon and name in the dash, Alt+Tab, the app grid)
#[cfg(target_os = "linux")]
fn set_wm_class(win: &Window) {
    let Ok(x) = x11_dl::xlib::Xlib::open() else { return };
    let id = win.get_window_handle() as std::os::raw::c_ulong;
    if id == 0 {
        return;
    }
    unsafe {
        let d = (x.XOpenDisplay)(std::ptr::null());
        if d.is_null() {
            return;
        }
        let name = b"memrbcv-view\0";
        let mut hint = x11_dl::xlib::XClassHint { res_name: name.as_ptr() as *mut _, res_class: name.as_ptr() as *mut _ };
        (x.XSetClassHint)(d, id, &mut hint);
        (x.XFlush)(d);
        (x.XCloseDisplay)(d);
    }
}

