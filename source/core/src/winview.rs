//! Win32 3D view control shared by the standalone viewer and the Explorer preview handler:
//! software-rendered shape in a DIB section, GDI text overlay, orbit / pan / zoom with the mouse,
//! keyboard stepping through chains, background computation of gradient norms.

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

#[inline]
fn zeroed<T>() -> T {
    unsafe { std::mem::zeroed() }
}

const CLASS: PCWSTR = w!("MemRBCV_View3D");
const WM_APP_GRAD: u32 = WM_APP + 1;
const WM_APP_PREFETCH: u32 = WM_APP + 2;
const QUANTITIES: [&str; 6] = ["E/Es", "Wb", "Ws", "C", "v", "Nsp"];
const TIMER_PLAY: usize = 1;
const DEFAULT_PHI: f64 = -60.0;

pub struct ViewState {
    pub doc: Option<Arc<Doc>>,
    pub error: Option<String>,
    pub path: Option<PathBuf>,
    pub shape: usize,
    pub field: Field,
    pub theta: f64,
    pub phi: f64,
    zoom: f64,
    pan: (f64, f64),
    pub show_info: bool,
    playing: bool,
    drag: Option<(i32, i32, bool)>,
    radius: f32,
    pub bg: Option<[f32; 3]>,
    pub top_level: bool,
    pending: Vec<usize>,
    init_theta: f64,
    init_phi: f64,
    /// current view rotation (trackball; starts at view_matrix(theta, phi))
    pub rot: [[f64; 3]; 3],
    /// chain energy plot
    pub show_profile: bool,
    quantity: usize,
    profile: Option<(i32, i32, i32, i32)>,
    profile_x: Vec<i32>,
    press: Option<(i32, i32)>,
    scrub: bool,
    prefetch: Option<Arc<std::sync::atomic::AtomicBool>>,
    _busy: BusyGuard,
    /// cross-section plane: screen depth as a fraction of the shape radius (+1 in front, -1 behind), None = off
    pub section: Option<f64>,
    /// last selected main shape (chain member); s.shape >= n shows a $LA snapshot
    pub main: usize,
    /// mark the spicule tips
    pub show_tips: bool,
    /// pixels per model length unit of the last frame (for dragging the section plane)
    px_per_unit: f64,
}

impl Drop for ViewState {
    fn drop(&mut self) {
        if let Some(c) = &self.prefetch {
            c.store(true, std::sync::atomic::Ordering::Relaxed);
        }
    }
}

fn quantity(e: &crate::geom::Energy, q: usize) -> f64 {
    match q {
        0 => e.e_es,
        1 => e.wb,
        2 => e.ws,
        3 => e.curv,
        _ => e.v_red,
    }
}

/// compute all members of a chain in the background (energy plot)
fn start_prefetch(h: HWND, s: &mut ViewState) {
    let Some(doc) = s.doc.clone() else { return };
    if doc.n_shapes() < 2 || s.prefetch.is_some() {
        return;
    }
    let cancel = Arc::new(std::sync::atomic::AtomicBool::new(false));
    s.prefetch = Some(cancel.clone());
    let hv = h as isize;
    let start = s.shape;
    let guard = BusyGuard::new();
    std::thread::spawn(move || {
        let _guard = guard;
        let n = doc.n_shapes();
        for k in 0..n {
            if cancel.load(std::sync::atomic::Ordering::Relaxed) {
                return;
            }
            let j = (start + k) % n;
            if doc.cached_view(j).is_none() {
                let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                    doc.view(j);
                    doc.spicules(j);
                }));
                unsafe {
                    PostMessageW(hv as HWND, WM_APP_PREFETCH, j, 0);
                }
            }
        }
    });
}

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

/// number of live view windows, COM objects and background threads that use this module's code
/// (the preview DLL may only be unloaded when it is 0)
pub static BUSY: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

pub struct BusyGuard;
impl BusyGuard {
    pub fn new() -> BusyGuard {
        BUSY.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
        BusyGuard
    }
}
impl Default for BusyGuard {
    fn default() -> Self {
        BusyGuard::new()
    }
}
impl Drop for BusyGuard {
    fn drop(&mut self) {
        BUSY.fetch_sub(1, std::sync::atomic::Ordering::SeqCst);
    }
}

pub fn busy() -> usize {
    BUSY.load(std::sync::atomic::Ordering::SeqCst)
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

impl ViewState {
    pub fn new(doc: Result<Arc<Doc>, String>, field: Field, shape: usize, theta: f64, phi: f64, path: Option<PathBuf>, top_level: bool) -> ViewState {
        let (doc, error) = match doc {
            Ok(d) => (Some(d), None),
            Err(e) => (None, Some(e)),
        };
        let n = doc.as_ref().map(|d| d.n_shapes()).unwrap_or(0);
        ViewState {
            doc,
            error,
            path,
            shape: shape.min(n.saturating_sub(1)),
            field,
            theta,
            phi,
            zoom: 1.0,
            pan: (0.0, 0.0),
            show_info: true,
            playing: false,
            drag: None,
            radius: 0.0,
            bg: None,
            top_level,
            pending: Vec::new(),
            init_theta: theta,
            init_phi: phi,
            rot: crate::render::view_matrix(theta, phi),
            show_profile: true,
            quantity: 0,
            profile: None,
            profile_x: Vec::new(),
            press: None,
            scrub: false,
            prefetch: None,
            _busy: BusyGuard::new(),
            section: None,
            main: shape.min(n.saturating_sub(1)),
            show_tips: true,
            px_per_unit: 1.0,
        }
    }
    fn n(&self) -> usize {
        self.doc.as_ref().map(|d| d.n_shapes()).unwrap_or(0)
    }
    fn reset_view(&mut self) {
        self.theta = self.init_theta;
        self.phi = self.init_phi;
        self.rot = crate::render::view_matrix(self.theta, self.phi);
        self.zoom = 1.0;
        self.pan = (0.0, 0.0);
    }
    fn set_doc(&mut self, doc: Result<Arc<Doc>, String>, path: Option<PathBuf>) {
        let s = ViewState::new(doc, self.field, 0, self.init_theta, self.init_phi, path, self.top_level);
        let bg = self.bg;
        let (pr, q) = (self.show_profile, self.quantity);
        *self = s; // drop of the old state cancels its prefetch
        self.bg = bg;
        self.show_profile = pr;
        self.quantity = q;
    }
}

/// create the view as a child window (preview handler)
pub fn create_child(parent: HWND, rc: RECT, state: ViewState) -> Option<HWND> {
    register_class();
    let st = Box::into_raw(Box::new(state));
    unsafe {
        let h = CreateWindowExW(
            WINDOW_EX_STYLE::default(),
            CLASS,
            w!(""),
            WS_CHILD | WS_VISIBLE | WS_CLIPSIBLINGS,
            rc.left,
            rc.top,
            rc.right - rc.left,
            rc.bottom - rc.top,
            parent,
            std::ptr::null_mut(),
            module_instance(),
            st as *const _,
        );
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

/// top-level viewer window with message loop (standalone exe)
pub fn run_window(doc: Option<Arc<Doc>>, field: Field, shape: usize, theta: f64, phi: f64, path: Option<PathBuf>, quantity: usize) {
    register_class();
    let docr = doc.ok_or_else(|| "no file -- press O or drop a file here".to_string());
    let mut vs = ViewState::new(docr, field, shape, theta, phi, path, true);
    vs.quantity = quantity.min(QUANTITIES.len() - 1);
    let st = Box::into_raw(Box::new(vs));
    unsafe {
        let h = CreateWindowExW(
            WS_EX_ACCEPTFILES,
            CLASS,
            w!("MemRBCV viewer"),
            WS_OVERLAPPEDWINDOW | WS_VISIBLE,
            CW_USEDEFAULT,
            CW_USEDEFAULT,
            1000,
            820,
            std::ptr::null_mut(),
            std::ptr::null_mut(),
            module_instance(),
            st as *const _,
        );
        if h.is_null() {
            drop(Box::from_raw(st));
            return;
        }
        DragAcceptFiles(h, 1);
        update_title(h);
        SetFocus(h);
        let mut msg: MSG = zeroed();
        while GetMessageW(&mut msg, std::ptr::null_mut(), 0, 0) > 0 {
            TranslateMessage(&msg);
            DispatchMessageW(&msg);
        }
    }
}

unsafe fn state<'a>(h: HWND) -> Option<&'a mut ViewState> {
    let p = GetWindowLongPtrW(h, GWLP_USERDATA) as *mut ViewState;
    p.as_mut()
}

/// access the state of a view window (preview handler: background colour, focus)
pub fn with_state<R>(h: HWND, f: impl FnOnce(&mut ViewState) -> R) -> Option<R> {
    unsafe { state(h).map(f) }
}

unsafe fn update_title(h: HWND) {
    let Some(s) = state(h) else { return };
    if !s.top_level {
        return;
    }
    let name = s.doc.as_ref().map(|d| d.name.clone()).or_else(|| s.path.as_ref().map(|p| p.display().to_string())).unwrap_or_default();
    let lab = s.doc.as_ref().map(|d| d.shape_label(s.shape)).unwrap_or_default();
    let t = if s.n() > 1 || s.shape >= s.n() { format!("MemRBCV \u{2013} {name} \u{2013} {lab}") } else if name.is_empty() { "MemRBCV viewer".to_string() } else { format!("MemRBCV \u{2013} {name}") };
    SetWindowTextW(h, wide(&t).as_ptr());
}

unsafe fn redraw(h: HWND) {
    InvalidateRect(h, std::ptr::null(), 0);
}

fn ensure_grad(h: HWND, s: &mut ViewState) {
    let Some(doc) = s.doc.clone() else { return };
    let j = s.shape;
    if doc.n_shapes() == 0 || (doc.cached_grad(j).is_some() && doc.cached_spicules(j).is_some()) || s.pending.contains(&j) {
        return;
    }
    s.pending.push(j);
    let hv = h as isize;
    let guard = BusyGuard::new();
    std::thread::spawn(move || {
        let _guard = guard;
        let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| doc.spicules(j)));
        unsafe {
            PostMessageW(hv as HWND, WM_APP_PREFETCH, j, 0);
        }
        let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| doc.grad(j)));
        unsafe {
            PostMessageW(hv as HWND, WM_APP_GRAD, j, 0);
        }
    });
}

unsafe fn profile_select(h: HWND, s: &mut ViewState, x: i32) {
    if s.profile.is_none() || s.profile_x.len() < 2 {
        return;
    }
    let j = (0..s.profile_x.len()).min_by_key(|&j| (s.profile_x[j] - x).abs()).unwrap_or(0);
    if j != s.shape {
        set_shape(h, s, j as isize);
    }
}

unsafe fn set_shape(h: HWND, s: &mut ViewState, j: isize) {
    let n = s.n() as isize;
    if n == 0 {
        return;
    }
    s.shape = j.rem_euclid(n) as usize;
    s.main = s.shape;
    update_title(h);
    redraw(h);
}

/// step through the $LA coefficient snapshots (shown after the main shapes)
unsafe fn step_la(h: HWND, s: &mut ViewState, d: isize) {
    let Some(doc) = s.doc.clone() else { return };
    let (n, m) = (doc.n_shapes() as isize, doc.n_la() as isize);
    if m == 0 {
        return;
    }
    let cur = s.shape as isize - n;
    let k = if cur >= 0 { (cur + d).rem_euclid(m) } else if d > 0 { 0 } else { m - 1 };
    s.shape = (n + k) as usize;
    update_title(h);
    redraw(h);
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

fn full_info(s: &ViewState) -> String {
    match &s.doc {
        Some(d) => {
            let mut t = d.info_text();
            if d.n_shapes() > 0 {
                t += "\n";
                t += &Doc::table_header();
                t += "\n";
                if let Some(r) = d.table_row(s.shape, false) {
                    t += &r;
                    t += "\n";
                }
            }
            t += "\nStructure:\n";
            t += d.structure_depth(3);
            t
        }
        None => s.error.clone().unwrap_or_default(),
    }
}

unsafe fn open_path(h: HWND, p: PathBuf) {
    let doc = Doc::from_path(&p).map(Arc::new);
    if let Ok(d) = &doc {
        println!("\n{}", d.info_text());
    }
    if let Some(s) = state(h) {
        s.set_doc(doc, Some(p));
        ensure_grad(h, s);
        start_prefetch(h, s);
    }
    update_title(h);
    redraw(h);
}

extern "system" fn wndproc(h: HWND, msg: u32, wp: WPARAM, lp: LPARAM) -> LRESULT {
    unsafe {
        if msg == WM_NCCREATE {
            let cs = lp as *const CREATESTRUCTW;
            SetWindowLongPtrW(h, GWLP_USERDATA, (*cs).lpCreateParams as isize);
            return DefWindowProcW(h, msg, wp, lp);
        }
        if msg == WM_NCDESTROY {
            let p = GetWindowLongPtrW(h, GWLP_USERDATA) as *mut ViewState;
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
                ensure_grad(h, s);
                start_prefetch(h, s);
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
                redraw(h);
                0
            }
            WM_GETDLGCODE => (DLGC_WANTALLKEYS | DLGC_WANTARROWS | DLGC_WANTCHARS) as isize,
            WM_LBUTTONDOWN | WM_RBUTTONDOWN | WM_MBUTTONDOWN => {
                SetFocus(h);
                let (x, y) = xy(lp);
                SetCapture(h);
                if msg == WM_LBUTTONDOWN {
                    s.press = Some((x, y));
                    if let Some((px0, py0, px1, py1)) = s.profile {
                        if y >= py0 - 20 && y <= py1 + 20 && x >= px0 - 20 && x <= px1 + 20 {
                            s.scrub = true;
                            profile_select(h, s, x);
                            return 0;
                        }
                    }
                }
                let pan = msg != WM_LBUTTONDOWN || (GetKeyState(VK_SHIFT as i32) as u16 & 0x8000) != 0;
                s.drag = Some((x, y, pan));
                0
            }
            WM_LBUTTONUP | WM_RBUTTONUP | WM_MBUTTONUP => {
                s.drag = None;
                s.scrub = false;
                s.press = None;
                ReleaseCapture();
                0
            }
            WM_LBUTTONDBLCLK => {
                s.reset_view();
                redraw(h);
                0
            }
            WM_MOUSEMOVE => {
                if s.scrub {
                    profile_select(h, s, xy(lp).0);
                    return 0;
                }
                if let Some((x0, y0, pan)) = s.drag {
                    let (x, y) = xy(lp);
                    let (dx, dy) = ((x - x0) as f64, (y - y0) as f64);
                    if wp & 0x11 == 0x11 { // MK_LBUTTON | MK_MBUTTON
                        // left + middle button: shift the cross-section plane in screen depth
                        // (drag up = deeper into the screen); starts in front of the shape
                        let r = (s.radius as f64).max(1e-9);
                        let f = s.section.unwrap_or(1.05) + dy / (s.px_per_unit * r).max(1e-9);
                        s.section = Some(f.clamp(-1.1, 1.1));
                        s.drag = Some((x, y, pan));
                        redraw(h);
                        return 0;
                    }
                    if pan {
                        s.pan.0 += dx;
                        s.pan.1 += dy;
                    } else {
                        // trackball: horizontal drag about the screen y axis, vertical drag about the screen x axis
                        s.rot = crate::render::rotate_screen(&s.rot, 1, dx * 0.5);
                        s.rot = crate::render::rotate_screen(&s.rot, 0, dy * 0.5);
                    }
                    s.drag = Some((x, y, pan));
                    redraw(h);
                }
                0
            }
            WM_MOUSEWHEEL => {
                let d = ((wp >> 16) & 0xffff) as i16 as f64 / 120.0;
                s.zoom = (s.zoom * 1.12f64.powf(d)).clamp(0.05, 40.0);
                redraw(h);
                0
            }
            WM_KEYDOWN => {
                let k = wp as u16;
                let ctrl = (GetKeyState(VK_CONTROL as i32) as u16 & 0x8000) != 0;
                let shift = (GetKeyState(VK_SHIFT as i32) as u16 & 0x8000) != 0;
                match k {
                    VK_LEFT if shift => step_la(h, s, -1),
                    VK_RIGHT if shift => step_la(h, s, 1),
                    VK_LEFT | VK_PRIOR => set_shape(h, s, s.main as isize - if s.shape >= s.n() { 0 } else { 1 }),
                    VK_RIGHT | VK_NEXT => set_shape(h, s, s.main as isize + if s.shape >= s.n() { 0 } else { 1 }),
                    VK_HOME => set_shape(h, s, 0),
                    VK_END => set_shape(h, s, s.n() as isize - 1),
                    VK_UP => {
                        s.rot = crate::render::rotate_screen(&s.rot, 0, 5.0);
                        redraw(h)
                    }
                    VK_DOWN => {
                        s.rot = crate::render::rotate_screen(&s.rot, 0, -5.0);
                        redraw(h)
                    }
                    VK_SPACE => {
                        if s.n() > 1 {
                            s.playing = !s.playing;
                            if s.playing {
                                SetTimer(h, TIMER_PLAY, 120, None);
                            } else {
                                KillTimer(h, TIMER_PLAY);
                            }
                        }
                    }
                    VK_ADD | VK_OEM_PLUS => {
                        s.zoom *= 1.12;
                        redraw(h)
                    }
                    VK_SUBTRACT | VK_OEM_MINUS => {
                        s.zoom /= 1.12;
                        redraw(h)
                    }
                    VK_ESCAPE if s.top_level => {
                        DestroyWindow(h);
                    }
                    _ => match (k as u8 as char).to_ascii_uppercase() {
                        'F' => {
                            s.field = s.field.next();
                            redraw(h)
                        }
                        'I' => {
                            s.show_info = !s.show_info;
                            redraw(h)
                        }
                        'P' if s.n() > 1 => {
                            s.show_profile = !s.show_profile;
                            redraw(h)
                        }
                        'N' | 'T' => {
                            s.show_tips = !s.show_tips;
                            redraw(h)
                        }
                        'X' => {
                            s.section = if s.section.is_some() { None } else { Some(0.0) };
                            redraw(h)
                        }
                        'E' => {
                            s.quantity = (s.quantity + 1) % QUANTITIES.len();
                            redraw(h)
                        }
                        'R' => {
                            s.reset_view();
                            redraw(h)
                        }
                        'C' => copy_to_clipboard(h, &full_info(s)),
                        'O' if s.top_level => {
                            if let Some(p) = open_file_dialog(Some(h)) {
                                open_path(h, p);
                            }
                        }
                        'S' if s.top_level || ctrl => save_png(h, s),
                        _ => {}
                    },
                }
                0
            }
            WM_TIMER => {
                if wp == TIMER_PLAY {
                    set_shape(h, s, s.main as isize + 1);
                }
                0
            }
            WM_APP_PREFETCH => {
                if s.show_profile || wp == s.shape {
                    redraw(h);
                }
                0
            }
            WM_APP_GRAD => {
                s.pending.retain(|&j| j != wp);
                if wp == s.shape {
                    redraw(h);
                }
                0
            }
            WM_DROPFILES => {
                let hd = wp as HDROP;
                let mut buf = vec![0u16; 4096];
                let n = DragQueryFileW(hd, 0, buf.as_mut_ptr(), buf.len() as u32);
                DragFinish(hd);
                if n > 0 {
                    open_path(h, PathBuf::from(String::from_utf16_lossy(&buf[..n as usize])));
                }
                0
            }
            _ => DefWindowProcW(h, msg, wp, lp),
        }
    }
}

fn save_png(h: HWND, s: &ViewState) {
    let (Some(doc), Some(p)) = (&s.doc, &s.path) else { return };
    let mut rc: RECT = zeroed();
    unsafe {
        GetClientRect(h, &mut rc);
    }
    let (w, hh) = ((rc.right - rc.left).max(64) as usize, (rc.bottom - rc.top).max(64) as usize);
    if let Some((img, _)) = doc.render_ex(s.shape, s.field, w, hh, s.rot, s.zoom, s.pan, s.bg, Some(s.radius), true, s.section.map(|f| f * s.radius as f64), &[]) {
        let out = p.with_file_name(format!("{}_shape{}.png", p.file_stem().map(|x| x.to_string_lossy().into_owned()).unwrap_or_default(), s.shape + 1));
        match std::fs::write(&out, crate::render::png_bytes(&img)) {
            Ok(_) => println!("saved {}", out.display()),
            Err(e) => println!("cannot save {}: {e}", out.display()),
        }
    }
}

struct Gdi {
    mem: HDC,
    bmp: HBITMAP,
    old: HGDIOBJ,
    bits: *mut u32,
    w: i32,
    h: i32,
}

unsafe fn dib_bits(hdc: HDC, w: i32, h: i32) -> Option<(HBITMAP, *mut u32)> {
    let mut bi: BITMAPINFO = zeroed();
    bi.bmiHeader.biSize = std::mem::size_of::<BITMAPINFOHEADER>() as u32;
    bi.bmiHeader.biWidth = w;
    bi.bmiHeader.biHeight = -h;
    bi.bmiHeader.biPlanes = 1;
    bi.bmiHeader.biBitCount = 32;
    bi.bmiHeader.biCompression = BI_RGB;
    let mut bits: *mut core::ffi::c_void = std::ptr::null_mut();
    let bmp = CreateDIBSection(hdc, &bi, DIB_RGB_COLORS, &mut bits, std::ptr::null_mut(), 0);
    if bmp.is_null() || bits.is_null() {
        return None;
    }
    Some((bmp, bits as *mut u32))
}

unsafe fn dib(hdc: HDC, w: i32, h: i32) -> Option<Gdi> {
    let (bmp, bits) = dib_bits(hdc, w, h)?;
    let mem = CreateCompatibleDC(hdc);
    let old = SelectObject(mem, bmp);
    Some(Gdi { mem, bmp, old, bits, w, h })
}

unsafe fn blend_rect(g: &Gdi, x0: i32, y0: i32, x1: i32, y1: i32, c: u32, a: f32) {
    let (cr, cg, cb) = (((c >> 16) & 255) as f32, ((c >> 8) & 255) as f32, (c & 255) as f32);
    for y in y0.max(0)..y1.min(g.h) {
        for x in x0.max(0)..x1.min(g.w) {
            let p = g.bits.add((y * g.w + x) as usize);
            let v = *p;
            let (r, gg, b) = (((v >> 16) & 255) as f32, ((v >> 8) & 255) as f32, (v & 255) as f32);
            let m = |o: f32, n: f32| (o * (1.0 - a) + n * a) as u32;
            *p = (m(r, cr) << 16) | (m(gg, cg) << 8) | m(b, cb);
        }
    }
}

fn luminance(c: [f32; 3]) -> f32 {
    0.299 * c[0] + 0.587 * c[1] + 0.114 * c[2]
}

unsafe fn font(height: i32, weight: i32, face: PCWSTR, pitch: u32) -> HFONT {
    CreateFontW(-height, 0, 0, 0, weight, 0, 0, 0, 1 /* DEFAULT_CHARSET */, 0, 0, 5 /* CLEARTYPE_QUALITY */, pitch, face)
}

unsafe fn text_out(dc: HDC, x: i32, y: i32, t: &str) {
    let v: Vec<u16> = t.encode_utf16().collect();
    TextOutW(dc, x, y, v.as_ptr(), v.len() as i32);
}

unsafe fn text_width(dc: HDC, t: &str) -> i32 {
    let v: Vec<u16> = t.encode_utf16().collect();
    let mut sz: SIZE = zeroed();
    GetTextExtentPoint32W(dc, v.as_ptr(), v.len() as i32, &mut sz);
    sz.cx
}

unsafe fn paint(hwnd: HWND, hdc: HDC, s: &mut ViewState) {
    let mut rc: RECT = zeroed();
    GetClientRect(hwnd, &mut rc);
    let (w, h) = ((rc.right - rc.left).max(1), (rc.bottom - rc.top).max(1));
    let Some(g) = dib(hdc, w, h) else { return };
    let dark = s.bg.map(|c| luminance(c) < 0.45).unwrap_or(false);
    let fg: COLORREF = if dark { 0x00F0F0F0 } else { 0x00202020 };
    let panel = if dark { 0x00202020u32 } else { 0x00FFFFFFu32 };
    let small = w < 420 || h < 320;
    let fh = if small { 13 } else { 16 };
    let f_norm = font(fh, 400, w!("Segoe UI"), 0);
    let f_bold = font(fh, 700, w!("Segoe UI"), 0);
    let f_mono = font(fh - 1, 400, w!("Consolas"), 49 /* FIXED_PITCH | FF_MODERN */);
    let f_small = font((fh - 3).max(11), 400, w!("Segoe UI"), 0);
    let oldf = SelectObject(g.mem, f_norm);
    SetBkMode(g.mem, TRANSPARENT as i32);
    SetTextColor(g.mem, fg);

    let doc = s.doc.clone();
    let n = doc.as_ref().map(|d| d.n_shapes()).unwrap_or(0);
    // energy plot next to the 3D view (wide windows) or below it (narrow, tall ones)
    let plot_rect: Option<(i32, i32, i32, i32)> = if s.show_profile && n > 1 {
        if w >= 520 && h >= 220 {
            let pw = ((w as f32 * 0.38) as i32).clamp(260, 560);
            Some((w - pw, 0, pw, h))
        } else if h >= 320 {
            let ph = ((h as f32 * 0.3) as i32).clamp(120, 260);
            Some((0, h - ph, w, ph))
        } else {
            None
        }
    } else {
        None
    };
    let (vw, vh) = match plot_rect {
        Some((px, 0, _, _)) => (px, h),
        Some((_, py, _, _)) => (w, py),
        None => (w, h),
    };
    let bgc = s.bg.unwrap_or([0.96, 0.96, 0.97]);
    let rendered = doc.as_ref().and_then(|d| {
        if d.n_shapes() == 0 {
            return None;
        }
        let v = d.view(s.shape)?;
        s.radius = s.radius.max(v.radius);
        // keep the shape clear of the info panel
        let (zoom, pan) = if s.show_info && vh > 260 {
            let est = (if vw < 560 { 6 } else { 9 }) as f64 * (fh + 3) as f64;
            (s.zoom * 0.9, (s.pan.0, s.pan.1 + 0.35 * est))
        } else {
            (s.zoom, s.pan)
        };
        let marks: Vec<[f32; 3]> = if s.show_tips { d.cached_spicules(s.shape).map(|sp| sp.tips.clone()).unwrap_or_default() } else { Vec::new() };
        let r = s.radius as f64;
        let usable = (vw.min(vh) as f64) * if vw > 200 { 0.42 } else { 0.46 };
        s.px_per_unit = usable / r.max(1e-9) * zoom;
        d.render_ex(s.shape, s.field, vw as usize, vh as usize, s.rot, zoom, pan, s.bg, Some(s.radius), true, s.section.map(|f| f * r), &marks)
    });
    if let Some((px, py, pw, ph)) = plot_rect {
        let c = crate::render::rgb(if dark { [0.12, 0.12, 0.13] } else { [0.995, 0.995, 0.995] });
        for y in py..py + ph {
            std::slice::from_raw_parts_mut(g.bits.add((y * w + px) as usize), pw as usize).fill(c);
        }
    }
    match &rendered {
        Some((img, zl)) => {
            for y in 0..vh.min(img.h as i32) {
                std::ptr::copy_nonoverlapping(img.px.as_ptr().add(y as usize * img.w), g.bits.add((y * w) as usize), img.w.min(vw as usize));
            }
            if let Some((a, b)) = zl {
                // colour bar labels (geometry as render::colorbar)
                let margin = (vw as usize / 30).max(10) as i32;
                let bw = (vw as usize / 40).clamp(8, 18) as i32;
                let x0 = vw - margin - bw;
                let (y0, y1) = (vh / 5, vh - vh / 5);
                SetTextAlign(g.mem, TA_RIGHT);
                text_out(g.mem, x0 - 4, y0 - fh / 2, &crate::rser::fmt_g(*b as f64));
                text_out(g.mem, x0 - 4, y1 - fh / 2, &crate::rser::fmt_g(*a as f64));
                let lab = match s.field {
                    Field::H => "H",
                    Field::Alpha => "\u{3b1}",
                    Field::Beta => "\u{3b2}",
                    Field::None => "",
                };
                text_out(g.mem, x0 + bw, y0 - 2 * fh - 2, lab);
                SetTextAlign(g.mem, TA_LEFT);
            }
        }
        None => {
            let px = crate::render::rgb(bgc);
            for y in 0..vh {
                std::slice::from_raw_parts_mut(g.bits.add((y * w) as usize), vw as usize).fill(px);
            }
        }
    }
    // energy profile along the chain
    s.profile = None;
    if let (Some(r), Some(d)) = (plot_rect, &doc) {
        draw_profile(&g, d, s, r, fh, dark, f_norm, f_small);
    }

    // info panel
    let mut lines: Vec<String> = Vec::new();
    let mut mono: Vec<String> = Vec::new();
    match (&doc, &s.error) {
        (Some(d), _) => {
            if s.show_info {
                lines.push(d.name.clone());
                match &d.set {
                    Ok(set) => {
                        lines.push(format!("{}  \u{2013}  L = {}{}, N = {}", set.info.class, set.l, if set.pointsym { " (point-sym.)" } else { "" }, set.n));
                        if w < 560 {
                            if let Some(v) = d.view(s.shape) {
                                let e = &v.energy;
                                lines.push(format!("{}   C0 = {}", d.shape_label(s.shape), crate::rser::fmt_g(set.c0[s.shape])));
                                lines.push(format!("E/Es = {}   v = {}", crate::rser::fmt_g(e.e_es), crate::rser::fmt_g(e.v_red)));
                                if let Some(g) = d.cached_grad(s.shape) {
                                    lines.push(format!("|Gp| = {}", crate::rser::fmt_g(g.gp)));
                                }
                                if let Some(sp) = d.cached_spicules(s.shape) {
                                    lines.push(format!("spicules: {}", sp.n));
                                }
                            }
                        } else {
                            lines.extend(d.shape_lines(s.shape));
                            lines.push(format!("colour: {}", s.field.label()));
                            if set.n_la > 0 {
                                lines.push(format!("Shift+\u{2190}\u{2192}: {} coefficient snapshots in $LA", set.n_la));
                            }
                            if let Some(f) = s.section {
                                lines.push(format!("cross-section at depth {:+.2} R   (left+middle drag, X: off)", f));
                            }
                        }
                    }
                    Err(e) => {
                        lines.push(format!("no MemRBC shape: {e}"));
                        lines.push(d.format.clone());
                        mono.extend(d.structure_depth(2).lines().take(40).map(|l| l.to_string()));
                    }
                }
            } else if d.n_shapes() > 1 || s.shape >= d.n_shapes() {
                lines.push(d.shape_label(s.shape));
            }
        }
        (None, Some(e)) => {
            lines.push("MemRBCV viewer".into());
            for l in e.lines() {
                lines.push(l.to_string());
            }
        }
        _ => {}
    }
    if !lines.is_empty() || !mono.is_empty() {
        let lh = fh + 3;
        let mut tw = 0;
        for (i, l) in lines.iter().enumerate() {
            SelectObject(g.mem, if i == 0 { f_bold } else { f_norm });
            tw = tw.max(text_width(g.mem, l));
        }
        SelectObject(g.mem, f_mono);
        for l in &mono {
            tw = tw.max(text_width(g.mem, l));
        }
        let th = lh * (lines.len() + mono.len()) as i32;
        if rendered.is_some() {
            blend_rect(&g, 6, 6, 6 + tw + 16, 6 + th + 10, panel, 0.72);
        }
        let mut y = 11;
        for (i, l) in lines.iter().enumerate() {
            SelectObject(g.mem, if i == 0 { f_bold } else { f_norm });
            text_out(g.mem, 14, y, l);
            y += lh;
        }
        SelectObject(g.mem, f_mono);
        for l in &mono {
            text_out(g.mem, 14, y, l);
            y += lh;
        }
    }
    if rendered.is_some() && h > 200 && s.show_info {
        let chain = n > 1;
        let hint = if w < 560 {
            if chain { "drag \u{b7} wheel \u{b7} \u{2190}\u{2192} member \u{b7} P plot \u{b7} E quantity \u{b7} F colour \u{b7} I info" } else { "drag \u{b7} wheel \u{b7} F colour \u{b7} I info \u{b7} C copy" }
        } else if chain && s.top_level {
            "drag: rotate \u{b7} right-drag: pan \u{b7} wheel: zoom \u{b7} \u{2190}\u{2192}: member \u{b7} E: quantity \u{b7} P: plot \u{b7} Space: play \u{b7} F: colour \u{b7} left+middle drag / X: cross-section \u{b7} T: tips \u{b7} I: info \u{b7} C: copy \u{b7} S: PNG"
        } else if chain {
            "drag: rotate \u{b7} right-drag: pan \u{b7} wheel: zoom \u{b7} \u{2190}\u{2192}: member \u{b7} E: quantity \u{b7} P: plot \u{b7} Space: play \u{b7} F: colour \u{b7} left+middle drag / X: cross-section \u{b7} T: tips \u{b7} I: info"
        } else if s.top_level {
            "drag: rotate \u{b7} right-drag: pan \u{b7} wheel: zoom \u{b7} F: colour \u{b7} left+middle drag / X: cross-section \u{b7} T: tips \u{b7} I: info \u{b7} C: copy \u{b7} S: save PNG \u{b7} O: open"
        } else {
            "drag: rotate \u{b7} right-drag: pan \u{b7} wheel: zoom \u{b7} F: colour \u{b7} left+middle drag / X: cross-section \u{b7} T: tips \u{b7} I: info \u{b7} C: copy"
        };
        SetTextColor(g.mem, if dark { 0x00A0A0A0 } else { 0x00707070 });
        SelectObject(g.mem, f_small);
        let hint = if text_width(g.mem, hint) + 20 > vw {
            if chain { "drag \u{b7} wheel \u{b7} \u{2190}\u{2192} member \u{b7} E quantity \u{b7} P plot \u{b7} F colour \u{b7} L+M drag / X section \u{b7} I info" } else { "drag \u{b7} wheel \u{b7} F colour \u{b7} L+M drag / X section \u{b7} I info" }
        } else {
            hint
        };
        text_out(g.mem, 10, vh - fh - 4, hint);
    }
    BitBlt(hdc, 0, 0, w, h, g.mem, 0, 0, SRCCOPY);
    SelectObject(g.mem, oldf);
    for f in [f_norm, f_bold, f_mono, f_small] {
        DeleteObject(f);
    }
    SelectObject(g.mem, g.old);
    DeleteObject(g.bmp);
    DeleteDC(g.mem);
    ensure_grad(hwnd, s);
}

/// render a shape into a 32-bit top-down HBITMAP with premultiplied alpha (thumbnail provider)
pub fn thumbnail_bitmap(doc: &Doc, size: u32) -> Option<HBITMAP> {
    let n = size.clamp(16, 2048) as usize;
    let (img, _) = doc.render_ex(0, Field::H, n, n, crate::render::view_matrix(0.0, DEFAULT_PHI), 1.08, (0.0, 0.0), Some([1.0, 1.0, 1.0]), None, false, None, &[])?;
    unsafe {
        let (bmp, bits) = dib_bits(std::ptr::null_mut(), n as i32, n as i32)?;
        let dst = std::slice::from_raw_parts_mut(bits, n * n);
        for (d, &p) in dst.iter_mut().zip(img.px.iter()) {
            // white background -> transparent
            *d = if p == 0x00FFFFFF { 0 } else { p | 0xFF00_0000 };
        }
        Some(bmp)
    }
}

unsafe fn put(g: &Gdi, x: i32, y: i32, c: u32) {
    if x >= 0 && y >= 0 && x < g.w && y < g.h {
        *g.bits.add((y * g.w + x) as usize) = c;
    }
}

unsafe fn frame(g: &Gdi, x0: i32, y0: i32, x1: i32, y1: i32, c: u32, t: i32) {
    for k in 0..t {
        for x in x0..=x1 {
            put(g, x, y0 + k, c);
            put(g, x, y1 - k, c);
        }
        for y in y0..=y1 {
            put(g, x0 + k, y, c);
            put(g, x1 - k, y, c);
        }
    }
}

unsafe fn line(g: &Gdi, x0: i32, y0: i32, x1: i32, y1: i32, c: u32, thick: bool) {
    let (dx, dy) = ((x1 - x0).abs(), -(y1 - y0).abs());
    let (sx, sy) = (if x0 < x1 { 1 } else { -1 }, if y0 < y1 { 1 } else { -1 });
    let (mut x, mut y, mut err) = (x0, y0, dx + dy);
    loop {
        put(g, x, y, c);
        if thick {
            put(g, x, y + 1, c);
            put(g, x + 1, y, c);
        }
        if x == x1 && y == y1 {
            break;
        }
        let e2 = 2 * err;
        if e2 >= dy {
            err += dy;
            x += sx;
        }
        if e2 <= dx {
            err += dx;
            y += sy;
        }
    }
}

#[allow(clippy::too_many_arguments)]
unsafe fn draw_profile(g: &Gdi, d: &Doc, s: &mut ViewState, r: (i32, i32, i32, i32), fh: i32, dark: bool, f_norm: HFONT, f_small: HFONT) {
    let n = d.n_shapes();
    let (rx, ry, rw, rh) = r;
    let (fg, grid, line_c, accent) = if dark { (0x00F0F0F0u32, 0x00404048u32, 0x0090C0FFu32, 0x00FF7050u32) } else { (0x00202020u32, 0x00D8D8DCu32, 0x00305090u32, 0x00D03020u32) };
    let x0 = rx + 72;
    let x1 = rx + rw - 22;
    let y0 = ry + 3 * fh + 36;
    let y1 = ry + rh - 3 * fh - 14;
    if x1 - x0 < 40 || y1 - y0 < 30 {
        return;
    }
    s.profile = Some((x0, y0, x1, y1));
    if rx > 0 {
        frame(g, rx, ry, rx, ry + rh - 1, grid, 1);
    } else {
        frame(g, rx, ry, rx + rw - 1, ry, grid, 1);
    }
    let vals: Vec<Option<f64>> = (0..n)
        .map(|j| if s.quantity == 5 { d.cached_spicules(j).map(|sp| sp.n as f64) } else { d.cached_view(j).map(|v| quantity(&v.energy, s.quantity)) })
        .collect();
    let fin: Vec<f64> = vals.iter().flatten().copied().filter(|v| v.is_finite()).collect();
    let (mut lo, mut hi) = fin.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &v| (a.min(v), b.max(v)));
    if !lo.is_finite() {
        lo = 0.0;
        hi = 1.0;
    }
    if hi - lo < 1e-12 * hi.abs().max(1.0) {
        lo -= 0.5 * lo.abs().max(1e-6);
        hi += 0.5 * hi.abs().max(1e-6);
    }
    let pad = 0.06 * (hi - lo);
    let (lo, hi) = (lo - pad, hi + pad);
    // horizontal grid lines: integer values for the spicule count, otherwise 5 evenly spaced levels
    let levels: Vec<f64> = if s.quantity == 5 {
        // integer step 1, 2, 5, 10, 20, 50, ... with at most about 12 lines
        let raw = (hi - lo) / 12.0;
        let mut step = 1.0;
        for k in 0.. {
            let st = [1.0, 2.0, 5.0][k % 3] * 10f64.powi((k / 3) as i32);
            if st >= raw {
                step = st;
                break;
            }
        }
        let first = (lo / step).ceil() * step;
        (0..).map(|k| first + k as f64 * step).take_while(|&v| v <= hi).collect()
    } else {
        (0..=4).map(|k| hi - (hi - lo) * k as f64 / 4.0).collect()
    };
    // x axis: C0 when it changes monotonically along the chain (C0 series), otherwise the member index
    let c0: Vec<f64> = d.set.as_ref().map(|st| st.c0.iter().take(n).copied().collect()).unwrap_or_default();
    let mono = c0.len() == n && (c0.windows(2).all(|p| p[1] > p[0]) || c0.windows(2).all(|p| p[1] < p[0]));
    let xs: Vec<f64> = if mono { c0.clone() } else { (1..=n).map(|j| j as f64).collect() };
    let (xlo, xhi) = (xs[0].min(xs[n - 1]), xs[0].max(xs[n - 1]));
    let xpos = |t: f64| x0 + ((x1 - x0) as f64 * (t - xlo) / (xhi - xlo)).round() as i32;
    s.profile_x = xs.iter().map(|&t| xpos(t)).collect();
    let pxs = s.profile_x.clone();
    let px = |j: usize| pxs[j];
    let py = |v: f64| y1 - ((y1 - y0) as f64 * (v - lo) / (hi - lo)).round() as i32;
    for &v in &levels {
        let y = py(v);
        for x in x0..=x1 {
            put(g, x, y, grid);
        }
    }
    let mut last: Option<(i32, i32)> = None;
    for (j, v) in vals.iter().enumerate() {
        match v {
            Some(v) if v.is_finite() => {
                let p = (px(j), py(*v));
                if let Some(q) = last {
                    line(g, q.0, q.1, p.0, p.1, line_c, true);
                }
                for dy in -2..=2 {
                    for dx in -2..=2 {
                        put(g, p.0 + dx, p.1 + dy, line_c);
                    }
                }
                last = Some(p);
            }
            _ => last = None,
        }
    }
    let cur_m = s.main.min(n - 1);
    let xc = px(cur_m);
    for y in y0..=y1 {
        if (y / 3) % 2 == 0 {
            put(g, xc, y, accent);
        }
    }
    if let Some(Some(v)) = vals.get(cur_m) {
        let yc = py(*v);
        for dy in -4..=4 {
            for dx in -4..=4 {
                if dx * dx + dy * dy <= 16 {
                    put(g, xc + dx, yc + dy, accent);
                }
            }
        }
    }
    SetTextColor(g.mem, fg);
    SelectObject(g.mem, f_norm);
    let comp = d.n_computed();
    let qname = match s.quantity {
        0 => "energy E/Es",
        1 => "bending energy Wb (aJ)",
        2 => "SEN energy Ws (aJ)",
        3 => "integrated curvature C",
        4 => "reduced volume v",
        _ => "number of spicules",
    };
    let title = format!("{qname} along the chain{}", if comp < n { format!("  ({comp} / {n})") } else { String::new() });
    text_out(g.mem, rx + 14, ry + 8, &title);
    SelectObject(g.mem, f_small);
    text_out(g.mem, rx + 14, ry + 8 + fh + 4, "click / drag: member \u{b7} E: quantity \u{b7} P: hide");
    SelectObject(g.mem, f_norm);
    // current member
    let cur = match vals.get(cur_m) {
        Some(Some(v)) => format!("member {}{}:  {} = {}", cur_m + 1, if c0.len() == n { format!(" (C0 {})", crate::rser::fmt_g(c0[cur_m])) } else { String::new() }, QUANTITIES[s.quantity], crate::rser::fmt_g(*v)),
        _ => format!("member {}", cur_m + 1),
    };
    SetTextColor(g.mem, accent);
    text_out(g.mem, rx + 14, ry + 8 + 2 * (fh + 4), &cur);
    SetTextColor(g.mem, fg);
    // axes labels
    SelectObject(g.mem, f_small);
    SetTextAlign(g.mem, TA_RIGHT);
    for &v in &levels {
        let y = py(v);
        let l = if s.quantity == 5 { format!("{}", v.round() as i64) } else { crate::rser::fmt_g(v) };
        for x in x0 - 4..x0 {
            put(g, x, y, fg);
        }
        text_out(g.mem, x0 - 8, y - fh / 2 + 1, &l);
    }
    SetTextAlign(g.mem, 6 /* TA_CENTER */);
    for k in 0..=4 {
        let t = xlo + (xhi - xlo) * k as f64 / 4.0;
        let x = xpos(t);
        for y in y1..y1 + 4 {
            put(g, x, y, fg);
        }
        let l = if mono { crate::rser::fmt_g((t * 1e4).round() / 1e4) } else { format!("{}", t.round() as i64) };
        text_out(g.mem, x, y1 + 6, &l);
    }
    text_out(g.mem, (x0 + x1) / 2, y1 + fh + 10, if mono { "C0" } else { "member" });
    SetTextAlign(g.mem, TA_LEFT);
    SetTextColor(g.mem, fg);
}
