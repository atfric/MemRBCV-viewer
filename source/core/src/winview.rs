//! Win32 window layer of the viewer (standalone window and Explorer preview-pane child): translates window
//! messages into [crate::ui::View] events, shows its image (SetDIBitsToDevice) and provides clipboard, file dialog,
//! title, drag & drop and the animation timer. All viewer logic and drawing is in ui.rs.

use crate::ui::{Button, Key, Mods, Notify, Resp, View};
use crate::{Doc, Field};
use std::path::PathBuf;
use std::sync::Arc;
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

#[inline]
fn zeroed<T>() -> T {
    unsafe { std::mem::zeroed() }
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

static REGISTERED: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

/// unregister the window class (before the DLL is unloaded)
pub fn unregister_class() {
    if REGISTERED.swap(false, std::sync::atomic::Ordering::SeqCst) {
        unsafe {
            UnregisterClassW(CLASS, module_instance());
        }
    }
}

fn register_class() {
    if REGISTERED.swap(true, std::sync::atomic::Ordering::SeqCst) {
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
        RegisterClassExW(&wc);
    }
}

/// create the view as a child window (preview handler)
pub fn create_child(parent: HWND, rc: RECT, state: View) -> Option<HWND> {
    register_class();
    let st = Box::into_raw(Box::new(state));
    unsafe {
        let h = CreateWindowExW(0, CLASS, w!(""), WS_CHILD | WS_VISIBLE | WS_CLIPSIBLINGS, rc.left, rc.top, rc.right - rc.left, rc.bottom - rc.top, parent, std::ptr::null_mut(), module_instance(), st as *const _);
        if h.is_null() {
            drop(Box::from_raw(st));
            None
        } else {
            Some(h)
        }
    }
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
    register_class();
    let docr = doc.ok_or_else(|| "no file -- press O or drop a file here".to_string());
    let mut vs = View::new(docr, field, shape, theta, phi, path, true);
    vs.quantity = quantity.min(crate::ui::QUANTITIES.len() - 1);
    let st = Box::into_raw(Box::new(vs));
    unsafe {
        let h = CreateWindowExW(WS_EX_ACCEPTFILES, CLASS, w!("MemRBCV viewer"), WS_OVERLAPPEDWINDOW | WS_VISIBLE, CW_USEDEFAULT, CW_USEDEFAULT, 1000, 820, std::ptr::null_mut(), std::ptr::null_mut(), module_instance(), st as *const _);
        if h.is_null() {
            drop(Box::from_raw(st));
            return;
        }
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

unsafe fn state<'a>(h: HWND) -> Option<&'a mut View> {
    let p = GetWindowLongPtrW(h, GWLP_USERDATA) as *mut View;
    p.as_mut()
}

/// access the state of a view window (preview handler: background colour)
pub fn with_state<R>(h: HWND, f: impl FnOnce(&mut View) -> R) -> Option<R> {
    unsafe { state(h).map(f) }
}

unsafe fn set_title(h: HWND) {
    let Some(s) = state(h) else { return };
    if s.top_level {
        SetWindowTextW(h, wide(&s.title()).as_ptr());
    }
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
            if !p.is_null() {
                std::ptr::copy_nonoverlapping(wtext.as_ptr(), p, wtext.len());
                GlobalUnlock(hg);
                SetClipboardData(13 /* CF_UNICODETEXT */, hg);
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
        if let Some(p) = open_file_dialog(Some(h)) {
            if let Some(s) = state(h) {
                let r2 = s.open_path(p);
                apply(h, r2);
            }
        }
    }
    if r.title {
        set_title(h);
    }
    if let Some(s) = state(h) {
        if s.playing() {
            SetTimer(h, TIMER_PLAY, crate::ui::PLAY_MS as u32, None);
        } else {
            KillTimer(h, TIMER_PLAY);
        }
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
        k if (VK_NUMPAD0..=VK_NUMPAD9).contains(&k) => Key::Char((b'0' + (k - VK_NUMPAD0) as u8) as char),
        k if (b'A' as u16..=b'Z' as u16).contains(&k) || (b'0' as u16..=b'9' as u16).contains(&k) => Key::Char(k as u8 as char),
        _ => return None,
    })
}

unsafe fn paint(h: HWND, hdc: HDC, s: &mut View) {
    let mut rc: RECT = zeroed();
    GetClientRect(h, &mut rc);
    let (w, hh) = ((rc.right - rc.left).max(1), (rc.bottom - rc.top).max(1));
    let img = s.paint(w as usize, hh as usize);
    let mut bi: BITMAPINFO = zeroed();
    bi.bmiHeader.biSize = std::mem::size_of::<BITMAPINFOHEADER>() as u32;
    bi.bmiHeader.biWidth = img.w as i32;
    bi.bmiHeader.biHeight = -(img.h as i32);
    bi.bmiHeader.biPlanes = 1;
    bi.bmiHeader.biBitCount = 32;
    bi.bmiHeader.biCompression = BI_RGB;
    SetDIBitsToDevice(hdc, 0, 0, img.w as u32, img.h as u32, 0, 0, 0, img.h as u32, img.px.as_ptr() as *const _, &bi, DIB_RGB_COLORS);
}

extern "system" fn wndproc(h: HWND, msg: u32, wp: WPARAM, lp: LPARAM) -> LRESULT {
    unsafe {
        if msg == WM_NCCREATE {
            let cs = lp as *const CREATESTRUCTW;
            SetWindowLongPtrW(h, GWLP_USERDATA, (*cs).lpCreateParams as isize);
            return DefWindowProcW(h, msg, wp, lp);
        }
        if msg == WM_NCDESTROY {
            let p = GetWindowLongPtrW(h, GWLP_USERDATA) as *mut View;
            if !p.is_null() {
                SetWindowLongPtrW(h, GWLP_USERDATA, 0);
                let top = (*p).top_level;
                drop(Box::from_raw(p));
                if top {
                    PostQuitMessage(0);
                }
            }
            return DefWindowProcW(h, msg, wp, lp);
        }
        let Some(s) = state(h) else { return DefWindowProcW(h, msg, wp, lp) };
        let xy = |lp: LPARAM| ((lp & 0xffff) as i16 as i32, ((lp >> 16) & 0xffff) as i16 as i32);
        match msg {
            WM_CREATE => {
                let hv = h as isize;
                s.start(Arc::new(move |n: Notify| {
                    let (k, j) = n.encode();
                    PostMessageW(hv as HWND, WM_APP_NOTIFY, k, j as isize);
                }));
                0
            }
            WM_ERASEBKGND => 1,
            WM_PAINT => {
                let mut ps: PAINTSTRUCT = zeroed();
                let hdc = BeginPaint(h, &mut ps);
                let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| paint(h, hdc, s)));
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
                let r = s.mouse_down(b, x, y, mods());
                apply(h, r);
                0
            }
            WM_LBUTTONUP | WM_RBUTTONUP | WM_MBUTTONUP => {
                ReleaseCapture();
                let r = s.mouse_up();
                apply(h, r);
                0
            }
            WM_LBUTTONDBLCLK => {
                let r = s.double_click();
                apply(h, r);
                0
            }
            WM_MOUSEMOVE => {
                let (x, y) = xy(lp);
                let r = s.mouse_move(x, y, wp & 0x01 != 0, wp & 0x10 != 0);
                apply(h, r);
                0
            }
            WM_MOUSEWHEEL => {
                let d = ((wp >> 16) & 0xffff) as i16 as f64 / 120.0;
                let r = s.wheel(d);
                apply(h, r);
                0
            }
            WM_KEYDOWN => {
                if let Some(k) = map_key(wp as u16) {
                    let r = s.key(k, mods());
                    apply(h, r);
                }
                0
            }
            // Alt + letter (e.g. Alt+Z); Alt+F4, Alt+Space etc. stay with the system
            WM_SYSKEYDOWN if matches!(map_key(wp as u16), Some(Key::Char(c)) if c.is_ascii_alphabetic()) => {
                if let Some(k) = map_key(wp as u16) {
                    let r = s.key(k, mods());
                    apply(h, r);
                }
                0
            }
            // no menu beep for the Alt + letter keys handled above
            WM_SYSCHAR if (wp as u8 as char).is_ascii_alphabetic() => 0,
            WM_TIMER => {
                if wp == TIMER_PLAY {
                    let r = s.tick();
                    apply(h, r);
                }
                0
            }
            WM_APP_NOTIFY => {
                let r = s.notify(Notify::decode(wp, lp as usize));
                apply(h, r);
                0
            }
            WM_DROPFILES => {
                let hd = wp as HDROP;
                let mut buf = vec![0u16; 4096];
                let n = DragQueryFileW(hd, 0, buf.as_mut_ptr(), buf.len() as u32);
                DragFinish(hd);
                if n > 0 {
                    let r = s.open_path(PathBuf::from(String::from_utf16_lossy(&buf[..n as usize])));
                    apply(h, r);
                }
                0
            }
            _ => DefWindowProcW(h, msg, wp, lp),
        }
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
        if bmp.is_null() || bits.is_null() {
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
