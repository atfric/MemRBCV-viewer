//! Win32 window layer of the viewer (standalone window and Explorer preview-pane child): translates window
//! messages into [crate::ui::View] events, shows its image (SetDIBitsToDevice) and provides clipboard, file dialog,
//! title, drag & drop and the animation timer. All viewer logic and drawing is in ui.rs.

use crate::ui::{Button, Key, Mods, Notify, Resp, View};
use crate::{Doc, Field};
use std::cell::{Cell, RefCell};
use std::path::PathBuf;
use std::sync::{Arc, Mutex};
use windows_sys::core::{w, PCWSTR, PWSTR};
use windows_sys::Win32::Foundation::*;
use windows_sys::Win32::Graphics::Gdi::*;
use windows_sys::Win32::System::DataExchange::*;
use windows_sys::Win32::System::LibraryLoader::*;
use windows_sys::Win32::System::Memory::*;
use windows_sys::Win32::UI::Controls::Dialogs::*;
use windows_sys::Win32::UI::Input::KeyboardAndMouse::*;
use windows_sys::Win32::UI::Shell::*;
use windows_sys::Win32::UI::WindowsAndMessaging::*;

pub use crate::ui::{busy, BusyGuard, BUSY};

/// the state of a view window (name kept for the preview handler)
pub type ViewState = View;

/// all-zero value of a plain Win32 struct (unsafe: only for types where all-zero is valid)
#[inline]
unsafe fn zeroed<T>() -> T {
    std::mem::zeroed()
}

/// what a view window owns (behind GWLP_USERDATA): the view, borrowed only briefly and never across calls that can
/// re-enter the window procedure (dialogs, DestroyWindow, …), and the alive flag that background threads check
/// before posting to the window
struct Slot {
    view: RefCell<View>,
    alive: Arc<Mutex<bool>>,
}

const CLASS: PCWSTR = w!("MemRBCV_View3D");
const WM_APP_NOTIFY: u32 = WM_APP + 1;
const TIMER_PLAY: usize = 1;

fn wide(s: &str) -> Vec<u16> {
    s.encode_utf16().chain(std::iter::once(0)).collect()
}

fn module_instance() -> HINSTANCE {
    unsafe {
        let mut h: HMODULE = std::ptr::null_mut();
        let addr = module_instance as *const () as *const u16;
        if GetModuleHandleExW(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS | GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT, addr, &mut h) != 0 {
            h
        } else {
            GetModuleHandleW(std::ptr::null())
        }
    }
}

static REGISTERED: Mutex<bool> = Mutex::new(false);

/// unregister the window class (before the DLL is unloaded)
pub fn unregister_class() {
    let mut r = REGISTERED.lock().unwrap_or_else(|e| e.into_inner());
    if *r {
        unsafe {
            UnregisterClassW(CLASS, module_instance());
        }
        *r = false;
    }
}

/// register the window class once; under the lock, so a second thread waits until it is registered
fn register_class() {
    let mut r = REGISTERED.lock().unwrap_or_else(|e| e.into_inner());
    if *r {
        return;
    }
    unsafe {
        let mut wc: WNDCLASSEXW = zeroed();
        wc.cbSize = std::mem::size_of::<WNDCLASSEXW>() as u32;
        wc.style = CS_HREDRAW | CS_VREDRAW | CS_DBLCLKS;
        wc.lpfnWndProc = Some(wndproc);
        wc.hInstance = module_instance();
        wc.hCursor = LoadCursorW(std::ptr::null_mut(), IDC_ARROW);
        // icon resource 1 of the executable (memrbcv-view.exe); none in foreign hosts
        wc.hIcon = LoadIconW(GetModuleHandleW(std::ptr::null()), 1 as PCWSTR);
        wc.hIconSm = wc.hIcon;
        wc.lpszClassName = CLASS;
        if RegisterClassExW(&wc) != 0 || GetLastError() == ERROR_CLASS_ALREADY_EXISTS {
            *r = true;
        }
    }
}

/// create a view window; the state is handed over through a cell that WM_NCCREATE empties, so it is owned either
/// by the window (freed in WM_NCDESTROY) or, if the window was never created, still by the cell (freed here)
unsafe fn create(ex: u32, title: PCWSTR, style: u32, rc: (i32, i32, i32, i32), parent: HWND, view: View) -> Option<HWND> {
    register_class();
    let hand: Cell<Option<Box<Slot>>> = Cell::new(Some(Box::new(Slot { view: RefCell::new(view), alive: Arc::new(Mutex::new(true)) })));
    let h = CreateWindowExW(ex, CLASS, title, style, rc.0, rc.1, rc.2, rc.3, parent, std::ptr::null_mut(), module_instance(), &hand as *const _ as *const _);
    drop(hand.take());
    (!h.is_null()).then_some(h)
}

/// create the view as a child window (preview handler)
pub fn create_child(parent: HWND, rc: RECT, state: View) -> Option<HWND> {
    unsafe { create(0, w!(""), WS_CHILD | WS_VISIBLE | WS_CLIPSIBLINGS, (rc.left, rc.top, rc.right - rc.left, rc.bottom - rc.top), parent, state) }
}

pub fn message_box(title: &str, text: &str) {
    unsafe {
        MessageBoxW(std::ptr::null_mut(), wide(text).as_ptr(), wide(title).as_ptr(), MB_OK | MB_ICONWARNING);
    }
}

pub fn open_file_dialog(owner: Option<HWND>) -> Option<PathBuf> {
    unsafe {
        let mut buf = vec![0u16; 4096];
        let filter: Vec<u16> = "MemRBC shape files (*.qs2;*.qdata;*.rds;*.RData;*.rda;*.rdat)\0*.qs2;*.qdata;*.rds;*.RData;*.rda;*.rdat\0All files (*.*)\0*.*\0\0".encode_utf16().collect();
        let mut ofn: OPENFILENAMEW = zeroed();
        ofn.lStructSize = std::mem::size_of::<OPENFILENAMEW>() as u32;
        ofn.hwndOwner = owner.unwrap_or(std::ptr::null_mut());
        ofn.lpstrFilter = filter.as_ptr();
        ofn.lpstrFile = buf.as_mut_ptr() as PWSTR;
        ofn.nMaxFile = buf.len() as u32;
        ofn.lpstrTitle = w!("Open MemRBC shape file");
        ofn.Flags = OFN_FILEMUSTEXIST | OFN_PATHMUSTEXIST | OFN_EXPLORER;
        if GetOpenFileNameW(&mut ofn) != 0 {
            let n = buf.iter().position(|&c| c == 0).unwrap_or(0);
            Some(PathBuf::from(String::from_utf16_lossy(&buf[..n])))
        } else {
            None
        }
    }
}

/// file dialog without owner window
pub fn pick_file() -> Option<PathBuf> {
    open_file_dialog(None)
}

/// top-level viewer window with message loop (standalone exe)
pub fn run_window(doc: Option<Arc<Doc>>, field: Field, shape: usize, theta: f64, phi: f64, path: Option<PathBuf>, quantity: usize) {
    let docr = doc.ok_or_else(|| "no file -- press O or drop a file here".to_string());
    let mut vs = View::new(docr, field, shape, theta, phi, path, true);
    vs.quantity = quantity.min(crate::ui::QUANTITIES.len() - 1);
    unsafe {
        let Some(h) = create(WS_EX_ACCEPTFILES, w!("MemRBCV viewer"), WS_OVERLAPPEDWINDOW | WS_VISIBLE, (CW_USEDEFAULT, CW_USEDEFAULT, 1000, 820), std::ptr::null_mut(), vs) else { return };
        DragAcceptFiles(h, 1);
        set_title(h);
        SetFocus(h);
        let mut msg: MSG = zeroed();
        while GetMessageW(&mut msg, std::ptr::null_mut(), 0, 0) > 0 {
            TranslateMessage(&msg);
            DispatchMessageW(&msg);
        }
    }
}

/// run `f` on the view of window `h` with a short borrow; None if `h` is no view window (of this module) or the view
/// is borrowed already (a message that re-entered the window procedure)
fn with_view<R>(h: HWND, f: impl FnOnce(&mut View) -> R) -> Option<R> {
    unsafe {
        if h.is_null() {
            return None;
        }
        let p = GetWindowLongPtrW(h, GWLP_USERDATA) as *const Slot;
        let slot = p.as_ref()?;
        let mut v = slot.view.try_borrow_mut().ok()?;
        Some(f(&mut v))
    }
}

/// access the state of a view window (preview handler: background colour)
pub fn with_state<R>(h: HWND, f: impl FnOnce(&mut View) -> R) -> Option<R> {
    with_view(h, f)
}

unsafe fn set_title(h: HWND) {
    let Some(t) = with_view(h, |s| s.top_level.then(|| s.title())).flatten() else { return };
    SetWindowTextW(h, wide(&t).as_ptr());
}

fn copy_to_clipboard(h: HWND, text: &str) {
    unsafe {
        if OpenClipboard(h) == 0 {
            return;
        }
        EmptyClipboard();
        let wtext: Vec<u16> = text.replace('\n', "\r\n").encode_utf16().chain(std::iter::once(0)).collect();
        let hg = GlobalAlloc(GMEM_MOVEABLE, wtext.len() * 2);
        if !hg.is_null() {
            let p = GlobalLock(hg) as *mut u16;
            // the clipboard owns the memory only if SetClipboardData succeeds; otherwise it is ours to free
            let owned = !p.is_null() && {
                std::ptr::copy_nonoverlapping(wtext.as_ptr(), p, wtext.len());
                GlobalUnlock(hg);
                !SetClipboardData(13 /* CF_UNICODETEXT */, hg).is_null()
            };
            if !owned {
                GlobalFree(hg);
            }
        }
        CloseClipboard();
    }
}

/// carry out what the view asks for
unsafe fn apply(h: HWND, r: Resp) {
    if let Some(t) = &r.copy {
        copy_to_clipboard(h, t);
    }
    if r.open_dialog {
        // the dialog runs a message loop: no borrow of the view is held here
        if let Some(p) = open_file_dialog(Some(h)) {
            if let Some(r2) = with_view(h, |s| s.open_path(p)) {
                apply(h, r2);
            }
        }
    }
    if r.title {
        set_title(h);
    }
    match with_view(h, |s| s.playing()) {
        Some(true) => {
            SetTimer(h, TIMER_PLAY, crate::ui::PLAY_MS as u32, None);
        }
        Some(false) => {
            KillTimer(h, TIMER_PLAY);
        }
        None => {}
    }
    if r.redraw {
        InvalidateRect(h, std::ptr::null(), 0);
    }
    if r.close {
        DestroyWindow(h);
    }
}

fn mods() -> Mods {
    unsafe { Mods { shift: (GetKeyState(VK_SHIFT as i32) as u16 & 0x8000) != 0, ctrl: (GetKeyState(VK_CONTROL as i32) as u16 & 0x8000) != 0, alt: (GetKeyState(VK_MENU as i32) as u16 & 0x8000) != 0 } }
}

fn map_key(k: u16) -> Option<Key> {
    Some(match k {
        VK_LEFT => Key::Left,
        VK_RIGHT => Key::Right,
        VK_UP => Key::Up,
        VK_DOWN => Key::Down,
        VK_PRIOR => Key::PageUp,
        VK_NEXT => Key::PageDown,
        VK_HOME => Key::Home,
        VK_END => Key::End,
        VK_SPACE => Key::Space,
        VK_DELETE => Key::Delete,
        VK_ADD | VK_OEM_PLUS => Key::Plus,
        VK_SUBTRACT | VK_OEM_MINUS => Key::Minus,
        VK_ESCAPE => Key::Escape,
        VK_RETURN => Key::Enter,
        VK_BACK => Key::Backspace,
        VK_TAB => Key::Tab,
        VK_OEM_PERIOD | VK_DECIMAL | VK_OEM_COMMA => Key::Char('.'),
        k if (VK_NUMPAD0..=VK_NUMPAD9).contains(&k) => Key::Char((b'0' + (k - VK_NUMPAD0) as u8) as char),
        k if (b'A' as u16..=b'Z' as u16).contains(&k) || (b'0' as u16..=b'9' as u16).contains(&k) => Key::Char(k as u8 as char),
        _ => return None,
    })
}

unsafe fn paint(h: HWND, hdc: HDC) {
    let mut rc: RECT = zeroed();
    GetClientRect(h, &mut rc);
    let (w, hh) = ((rc.right - rc.left).max(1), (rc.bottom - rc.top).max(1));
    let Some(img) = with_view(h, |s| s.paint(w as usize, hh as usize)) else { return };
    let mut bi: BITMAPINFO = zeroed();
    bi.bmiHeader.biSize = std::mem::size_of::<BITMAPINFOHEADER>() as u32;
    bi.bmiHeader.biWidth = img.w as i32;
    bi.bmiHeader.biHeight = -(img.h as i32);
    bi.bmiHeader.biPlanes = 1;
    bi.bmiHeader.biBitCount = 32;
    bi.bmiHeader.biCompression = BI_RGB;
    SetDIBitsToDevice(hdc, 0, 0, img.w as u32, img.h as u32, 0, 0, 0, img.h as u32, img.px.as_ptr() as *const _, &bi, DIB_RGB_COLORS);
}

/// window procedure: no panic may unwind into Windows (the process would abort); a panic in a handler is caught and
/// the message is passed to DefWindowProcW
extern "system" fn wndproc(h: HWND, msg: u32, wp: WPARAM, lp: LPARAM) -> LRESULT {
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| unsafe { handle(h, msg, wp, lp) })) {
        Ok(r) => r,
        Err(_) => unsafe {
            if msg == WM_PAINT {
                ValidateRect(h, std::ptr::null());
                0
            } else {
                DefWindowProcW(h, msg, wp, lp)
            }
        },
    }
}

/// a view event: run it with a short borrow, then carry out the response without a borrow
unsafe fn event(h: HWND, f: impl FnOnce(&mut View) -> Resp) {
    if let Some(r) = with_view(h, f) {
        apply(h, r);
    }
}

unsafe fn handle(h: HWND, msg: u32, wp: WPARAM, lp: LPARAM) -> LRESULT {
    if msg == WM_NCCREATE {
        // take the state out of the hand-over cell of create(); from here on the window owns it
        let cs = lp as *const CREATESTRUCTW;
        let hand = (*cs).lpCreateParams as *const Cell<Option<Box<Slot>>>;
        if let Some(slot) = hand.as_ref().and_then(|c| c.take()) {
            SetWindowLongPtrW(h, GWLP_USERDATA, Box::into_raw(slot) as isize);
        }
        return DefWindowProcW(h, msg, wp, lp);
    }
    if msg == WM_NCDESTROY {
        let p = GetWindowLongPtrW(h, GWLP_USERDATA) as *mut Slot;
        if !p.is_null() {
            SetWindowLongPtrW(h, GWLP_USERDATA, 0);
            let slot = Box::from_raw(p);
            // background threads stop posting to this window (the handle may be reused afterwards)
            *slot.alive.lock().unwrap_or_else(|e| e.into_inner()) = false;
            let top = slot.view.try_borrow().map(|v| v.top_level).unwrap_or(false);
            drop(slot);
            if top {
                PostQuitMessage(0);
            }
        }
        return DefWindowProcW(h, msg, wp, lp);
    }
    let p = GetWindowLongPtrW(h, GWLP_USERDATA) as *const Slot;
    let Some(slot) = p.as_ref() else { return DefWindowProcW(h, msg, wp, lp) };
    let xy = |lp: LPARAM| ((lp & 0xffff) as i16 as i32, ((lp >> 16) & 0xffff) as i16 as i32);
    match msg {
        WM_CREATE => {
            let hv = h as isize;
            let alive = slot.alive.clone();
            with_view(h, |s| {
                s.start(Arc::new(move |n: Notify| {
                    let (k, j) = n.encode();
                    // the lock is held while posting, so WM_NCDESTROY cannot complete in between
                    let a = alive.lock().unwrap_or_else(|e| e.into_inner());
                    if *a {
                        PostMessageW(hv as HWND, WM_APP_NOTIFY, k, j as isize);
                    }
                }))
            });
            0
        }
        WM_ERASEBKGND => 1,
        WM_PAINT => {
            let mut ps: PAINTSTRUCT = zeroed();
            let hdc = BeginPaint(h, &mut ps);
            let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| paint(h, hdc)));
            EndPaint(h, &ps);
            0
        }
        WM_SIZE => {
            InvalidateRect(h, std::ptr::null(), 0);
            0
        }
        WM_GETDLGCODE => (DLGC_WANTALLKEYS | DLGC_WANTARROWS | DLGC_WANTCHARS) as isize,
        WM_LBUTTONDOWN | WM_RBUTTONDOWN | WM_MBUTTONDOWN => {
            SetFocus(h);
            SetCapture(h);
            let (x, y) = xy(lp);
            let b = match msg {
                WM_LBUTTONDOWN => Button::Left,
                WM_MBUTTONDOWN => Button::Middle,
                _ => Button::Right,
            };
            let m = mods();
            event(h, |s| s.mouse_down(b, x, y, m));
            0
        }
        WM_LBUTTONUP | WM_RBUTTONUP | WM_MBUTTONUP => {
            ReleaseCapture();
            event(h, |s| s.mouse_up());
            0
        }
        WM_LBUTTONDBLCLK => {
            event(h, |s| s.double_click());
            0
        }
        WM_MOUSEMOVE => {
            let (x, y) = xy(lp);
            event(h, |s| s.mouse_move(x, y, wp & 0x01 != 0, wp & 0x10 != 0));
            0
        }
        WM_MOUSEWHEEL => {
            let d = ((wp >> 16) & 0xffff) as i16 as f64 / 120.0;
            event(h, |s| s.wheel(d));
            0
        }
        WM_KEYDOWN => {
            if let Some(k) = map_key(wp as u16) {
                let m = mods();
                event(h, |s| s.key(k, m));
            }
            0
        }
        // Alt + letter (e.g. Alt+Z) and Alt + arrow keys (Alt+Up / Alt+Down: C0); Windows delivers them as system
        // keys. Alt+F4, Alt+Space, Alt+Tab etc. stay with the system
        WM_SYSKEYDOWN if matches!(map_key(wp as u16), Some(Key::Char(c)) if c.is_ascii_alphabetic()) || matches!(map_key(wp as u16), Some(Key::Up | Key::Down | Key::Left | Key::Right | Key::PageUp | Key::PageDown)) => {
            if let Some(k) = map_key(wp as u16) {
                let m = mods();
                event(h, |s| s.key(k, m));
            }
            0
        }
        // no menu beep for the Alt + letter keys handled above
        WM_SYSCHAR if (wp as u8 as char).is_ascii_alphabetic() => 0,
        WM_TIMER => {
            if wp == TIMER_PLAY {
                event(h, |s| s.tick());
            }
            0
        }
        WM_APP_NOTIFY => {
            let n = Notify::decode(wp, lp as usize);
            event(h, |s| s.notify(n));
            0
        }
        WM_DROPFILES => {
            let hd = wp as HDROP;
            let mut buf = vec![0u16; 4096];
            let n = (DragQueryFileW(hd, 0, buf.as_mut_ptr(), buf.len() as u32) as usize).min(buf.len());
            DragFinish(hd);
            if n > 0 {
                let path = PathBuf::from(String::from_utf16_lossy(&buf[..n]));
                event(h, |s| s.open_path(path));
            }
            0
        }
        _ => DefWindowProcW(h, msg, wp, lp),
    }
}

/// render a shape into a 32-bit top-down HBITMAP with alpha (thumbnail provider)
pub fn thumbnail_bitmap(doc: &Doc, size: u32) -> Option<HBITMAP> {
    let img = crate::ui::thumbnail_image(doc, size)?;
    unsafe {
        let mut bi: BITMAPINFO = zeroed();
        bi.bmiHeader.biSize = std::mem::size_of::<BITMAPINFOHEADER>() as u32;
        bi.bmiHeader.biWidth = img.w as i32;
        bi.bmiHeader.biHeight = -(img.h as i32);
        bi.bmiHeader.biPlanes = 1;
        bi.bmiHeader.biBitCount = 32;
        bi.bmiHeader.biCompression = BI_RGB;
        let mut bits: *mut core::ffi::c_void = std::ptr::null_mut();
        let bmp = CreateDIBSection(std::ptr::null_mut(), &bi, DIB_RGB_COLORS, &mut bits, std::ptr::null_mut(), 0);
        if bmp.is_null() {
            return None;
        }
        if bits.is_null() {
            DeleteObject(bmp);
            return None;
        }
        let dst = std::slice::from_raw_parts_mut(bits as *mut u32, img.w * img.h);
        for (d, &p) in dst.iter_mut().zip(img.px.iter()) {
            // white background -> transparent
            *d = if p == 0x00FFFFFF { 0 } else { p | 0xFF00_0000 };
        }
        Some(bmp)
    }
}
