//! Windows Explorer preview handler (interactive 3D in the preview pane) and thumbnail provider for MemRBC
//! shape files (.qs2, .qdata, .rds, .RData, .rda, .rdat). Plain COM in Rust (hand-written vtables).
//!
//! Register per user (no admin):   regsvr32 memrbcv_preview.dll
//! Unregister:                     regsvr32 /u memrbcv_preview.dll

#![cfg_attr(not(windows), allow(dead_code))]

#[cfg(windows)]
mod com {
    use memrbcv_core::winview::{self, ViewState};
    use memrbcv_core::{Doc, Field};
    use std::cell::RefCell;
    use std::ffi::c_void;
    use std::sync::atomic::{AtomicU32, Ordering};
    use std::sync::Arc;
    use windows_sys::core::{GUID, HRESULT, PCWSTR};
    use windows_sys::Win32::Foundation::*;
    use windows_sys::Win32::Graphics::Gdi::HBITMAP;
    use windows_sys::Win32::System::Com::CoTaskMemFree;
    use windows_sys::Win32::System::Registry::*;
    use windows_sys::Win32::UI::Input::KeyboardAndMouse::{GetFocus, SetFocus};
    use windows_sys::Win32::UI::Shell::{SHChangeNotify, SHCNE_ASSOCCHANGED, SHCNF_IDLIST};
    use windows_sys::Win32::UI::WindowsAndMessaging::*;

    pub const CLSID_PREVIEW: GUID = GUID::from_u128(0x7c3a2e51_9b4d_4f6a_8e21_3d5b6c7a8f91);
    pub const CLSID_THUMB: GUID = GUID::from_u128(0x7c3a2e52_9b4d_4f6a_8e21_3d5b6c7a8f91);
    const IID_IUNKNOWN: GUID = GUID::from_u128(0x00000000_0000_0000_c000_000000000046);
    const IID_ICLASSFACTORY: GUID = GUID::from_u128(0x00000001_0000_0000_c000_000000000046);
    const IID_IPREVIEWHANDLER: GUID = GUID::from_u128(0x8895b1c6_b41f_4c1c_a562_0d564250836f);
    const IID_IINITWITHSTREAM: GUID = GUID::from_u128(0xb824b49d_22ac_4161_ac8a_9916e8fa3f7f);
    const IID_IOBJECTWITHSITE: GUID = GUID::from_u128(0xfc4801a3_2ba9_11cf_a229_00aa003d7352);
    const IID_IOLEWINDOW: GUID = GUID::from_u128(0x00000114_0000_0000_c000_000000000046);
    const IID_IPREVIEWVISUALS: GUID = GUID::from_u128(0x196bf9a5_b346_4ef0_aa1e_5dcdb76768b1);
    const IID_ITHUMBNAILPROVIDER: GUID = GUID::from_u128(0xe357fccd_a995_4576_b01f_234630154e96);

    const S_OK: HRESULT = 0;
    const S_FALSE: HRESULT = 1;
    const E_NOINTERFACE: HRESULT = 0x80004002u32 as i32;
    const E_POINTER: HRESULT = 0x80004003u32 as i32;
    const E_FAIL: HRESULT = 0x80004005u32 as i32;
    const E_NOTIMPL: HRESULT = 0x80004001u32 as i32;
    const E_UNEXPECTED: HRESULT = 0x8000FFFFu32 as i32;
    const CLASS_E_NOAGGREGATION: HRESULT = 0x80040110u32 as i32;
    const CLASS_E_CLASSNOTAVAILABLE: HRESULT = 0x80040111u32 as i32;
    const SELFREG_E_CLASS: HRESULT = 0x80040201u32 as i32;

    pub const QS2_EXTENSIONS: [&str; 2] = [".qs2", ".qdata"];
    pub const EXTENSIONS: [&str; 6] = [".qs2", ".qdata", ".rds", ".RData", ".rda", ".rdat"];

    fn eq(a: &GUID, b: &GUID) -> bool {
        a.data1 == b.data1 && a.data2 == b.data2 && a.data3 == b.data3 && a.data4 == b.data4
    }

    fn guid_str(g: &GUID) -> String {
        format!(
            "{{{:08X}-{:04X}-{:04X}-{:02X}{:02X}-{:02X}{:02X}{:02X}{:02X}{:02X}{:02X}}}",
            g.data1, g.data2, g.data3, g.data4[0], g.data4[1], g.data4[2], g.data4[3], g.data4[4], g.data4[5], g.data4[6], g.data4[7]
        )
    }

    fn wide(s: &str) -> Vec<u16> {
        s.encode_utf16().chain(std::iter::once(0)).collect()
    }

    // ---- raw interfaces we call -------------------------------------------------------------------------

    #[repr(C)]
    struct IUnknownVtbl {
        query_interface: unsafe extern "system" fn(*mut c_void, *const GUID, *mut *mut c_void) -> HRESULT,
        add_ref: unsafe extern "system" fn(*mut c_void) -> u32,
        release: unsafe extern "system" fn(*mut c_void) -> u32,
    }

    #[repr(C)]
    struct STATSTG {
        pwcs_name: *mut u16,
        type_: u32,
        cb_size: u64,
        mtime: u64,
        ctime: u64,
        atime: u64,
        grf_mode: u32,
        grf_locks_supported: u32,
        clsid: GUID,
        grf_state_bits: u32,
        reserved: u32,
    }

    #[repr(C)]
    struct IStreamVtbl {
        base: IUnknownVtbl,
        read: unsafe extern "system" fn(*mut c_void, *mut c_void, u32, *mut u32) -> HRESULT,
        write: usize,
        seek: usize,
        set_size: usize,
        copy_to: usize,
        commit: usize,
        revert: usize,
        lock_region: usize,
        unlock_region: usize,
        stat: unsafe extern "system" fn(*mut c_void, *mut STATSTG, u32) -> HRESULT,
        clone: usize,
    }

    unsafe fn vtbl<T>(p: *mut c_void) -> &'static T {
        &**(p as *mut *const T)
    }

    /// run the body of a COM method so that no panic unwinds into the host (Explorer / prevhost): a panic becomes
    /// the error value `$err` (since Rust 1.81 an escaping panic would abort the host process)
    macro_rules! ffi {
        ($err:expr, $body:block) => {
            match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| $body)) {
                Ok(v) => v,
                Err(_) => $err,
            }
        };
    }

    /// largest file the preview / thumbnail handlers read (bytes); larger files are not previewed
    const MAX_STREAM: usize = 512 << 20;
    /// largest decompressed size in the handlers (the viewer itself allows 2 GiB)
    const MAX_DECOMPRESSED: u64 = 1 << 30;
    /// longest time for reading a file in the handlers
    const PARSE_TIMEOUT: std::time::Duration = std::time::Duration::from_secs(30);

    /// read a whole IStream (at most MAX_STREAM bytes) and its name, if available
    unsafe fn read_stream(stream: *mut c_void) -> Result<(Arc<Vec<u8>>, String), HRESULT> {
        if stream.is_null() {
            return Err(E_POINTER);
        }
        let vt: &IStreamVtbl = vtbl(stream);
        let mut name = String::new();
        let mut st: STATSTG = std::mem::zeroed();
        if (vt.stat)(stream, &mut st, 0) == S_OK && !st.pwcs_name.is_null() {
            let mut n = 0;
            while *st.pwcs_name.add(n) != 0 && n < 32768 {
                n += 1;
            }
            name = String::from_utf16_lossy(std::slice::from_raw_parts(st.pwcs_name, n));
            CoTaskMemFree(st.pwcs_name as *const c_void);
        }
        if st.cb_size > MAX_STREAM as u64 {
            return Err(E_FAIL);
        }
        let mut out = Vec::new();
        let mut buf = vec![0u8; 1 << 20];
        loop {
            let mut got = 0u32;
            let hr = (vt.read)(stream, buf.as_mut_ptr() as *mut c_void, buf.len() as u32, &mut got);
            if hr < 0 {
                return Err(hr);
            }
            let got = (got as usize).min(buf.len());
            out.extend_from_slice(&buf[..got]);
            if out.len() > MAX_STREAM {
                return Err(E_FAIL);
            }
            if got == 0 || hr == S_FALSE {
                break;
            }
        }
        Ok((Arc::new(out), name))
    }

    /// parse on a worker thread with a large stack (the host thread's stack size is not ours to choose), with the
    /// handler's limits; after PARSE_TIMEOUT the host gets an error (the worker finishes in the background)
    fn parse(bytes: Arc<Vec<u8>>, name: &str) -> Result<Arc<Doc>, String> {
        memrbcv_core::rser::set_max_decompressed(MAX_DECOMPRESSED);
        let n = name.to_string();
        let (tx, rx) = std::sync::mpsc::channel();
        let guard = winview::BusyGuard::new();
        std::thread::Builder::new()
            .stack_size(32 << 20)
            .spawn(move || {
                let _guard = guard;
                let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| Doc::from_bytes(&bytes, &n))).unwrap_or_else(|_| Err("internal error while reading the file".into()));
                let _ = tx.send(r);
            })
            .map_err(|e| e.to_string())?;
        match rx.recv_timeout(PARSE_TIMEOUT) {
            Ok(r) => r.map(Arc::new),
            Err(_) => Err("reading the file took too long".into()),
        }
    }

    // ---- preview handler ----------------------------------------------------------------------------------

    #[repr(C)]
    struct PreviewVtbl {
        base: IUnknownVtbl,
        set_window: unsafe extern "system" fn(*mut c_void, HWND, *const RECT) -> HRESULT,
        set_rect: unsafe extern "system" fn(*mut c_void, *const RECT) -> HRESULT,
        do_preview: unsafe extern "system" fn(*mut c_void) -> HRESULT,
        unload: unsafe extern "system" fn(*mut c_void) -> HRESULT,
        set_focus: unsafe extern "system" fn(*mut c_void) -> HRESULT,
        query_focus: unsafe extern "system" fn(*mut c_void, *mut HWND) -> HRESULT,
        translate_accelerator: unsafe extern "system" fn(*mut c_void, *const MSG) -> HRESULT,
    }
    #[repr(C)]
    struct InitStreamVtbl {
        base: IUnknownVtbl,
        initialize: unsafe extern "system" fn(*mut c_void, *mut c_void, u32) -> HRESULT,
    }
    #[repr(C)]
    struct SiteVtbl {
        base: IUnknownVtbl,
        set_site: unsafe extern "system" fn(*mut c_void, *mut c_void) -> HRESULT,
        get_site: unsafe extern "system" fn(*mut c_void, *const GUID, *mut *mut c_void) -> HRESULT,
    }
    #[repr(C)]
    struct OleWindowVtbl {
        base: IUnknownVtbl,
        get_window: unsafe extern "system" fn(*mut c_void, *mut HWND) -> HRESULT,
        context_sensitive_help: unsafe extern "system" fn(*mut c_void, BOOL) -> HRESULT,
    }
    #[repr(C)]
    struct VisualsVtbl {
        base: IUnknownVtbl,
        set_background_color: unsafe extern "system" fn(*mut c_void, COLORREF) -> HRESULT,
        set_font: unsafe extern "system" fn(*mut c_void, *const c_void) -> HRESULT,
        set_text_color: unsafe extern "system" fn(*mut c_void, COLORREF) -> HRESULT,
    }

    struct PreviewData {
        bytes: Option<Arc<Vec<u8>>>,
        name: String,
        parent: HWND,
        rect: RECT,
        hwnd: HWND,
        site: *mut c_void,
        bg: Option<[f32; 3]>,
    }

    #[repr(C)]
    struct Preview {
        v_ph: *const PreviewVtbl,
        v_iws: *const InitStreamVtbl,
        v_site: *const SiteVtbl,
        v_ow: *const OleWindowVtbl,
        v_vis: *const VisualsVtbl,
        refs: AtomicU32,
        data: RefCell<PreviewData>,
        _busy: winview::BusyGuard,
    }

    const OFF_PH: usize = 0;
    const OFF_IWS: usize = 1;
    const OFF_SITE: usize = 2;
    const OFF_OW: usize = 3;
    const OFF_VIS: usize = 4;

    /// the object behind an interface pointer (raw: the object may be freed by Release, so no reference to it is
    /// kept across that)
    unsafe fn pv(this: *mut c_void, off: usize) -> *mut Preview {
        (this as *mut *const c_void).sub(off) as *mut Preview
    }

    macro_rules! unknown_for {
        ($qi:ident, $ar:ident, $rl:ident, $off:expr) => {
            unsafe extern "system" fn $qi(this: *mut c_void, riid: *const GUID, ppv: *mut *mut c_void) -> HRESULT {
                ffi!(E_FAIL, { preview_qi(pv(this, $off), riid, ppv) })
            }
            unsafe extern "system" fn $ar(this: *mut c_void) -> u32 {
                (*pv(this, $off)).refs.fetch_add(1, Ordering::SeqCst) + 1
            }
            unsafe extern "system" fn $rl(this: *mut c_void) -> u32 {
                ffi!(0, { preview_release(pv(this, $off)) })
            }
        };
    }
    unknown_for!(ph_qi, ph_ar, ph_rl, OFF_PH);
    unknown_for!(iws_qi, iws_ar, iws_rl, OFF_IWS);
    unknown_for!(site_qi, site_ar, site_rl, OFF_SITE);
    unknown_for!(ow_qi, ow_ar, ow_rl, OFF_OW);
    unknown_for!(vis_qi, vis_ar, vis_rl, OFF_VIS);

    unsafe fn preview_qi(p: *mut Preview, riid: *const GUID, ppv: *mut *mut c_void) -> HRESULT {
        if ppv.is_null() || riid.is_null() {
            return E_POINTER;
        }
        let base = p as *mut *const c_void;
        let r = &*riid;
        let off = if eq(r, &IID_IUNKNOWN) || eq(r, &IID_IPREVIEWHANDLER) {
            OFF_PH
        } else if eq(r, &IID_IINITWITHSTREAM) {
            OFF_IWS
        } else if eq(r, &IID_IOBJECTWITHSITE) {
            OFF_SITE
        } else if eq(r, &IID_IOLEWINDOW) {
            OFF_OW
        } else if eq(r, &IID_IPREVIEWVISUALS) {
            OFF_VIS
        } else {
            *ppv = std::ptr::null_mut();
            return E_NOINTERFACE;
        };
        (*p).refs.fetch_add(1, Ordering::SeqCst);
        *ppv = base.add(off) as *mut c_void;
        S_OK
    }

    /// Release: the last reference destroys the window, releases the site and frees the object; the handles are
    /// taken out of the RefCell first, so no borrow is held while Windows or the site run code
    unsafe fn preview_release(ptr: *mut Preview) -> u32 {
        let n = (*ptr).refs.fetch_sub(1, Ordering::SeqCst).wrapping_sub(1);
        if n == 0 {
            let (hwnd, site) = {
                let mut d = (*ptr).data.borrow_mut();
                (std::mem::replace(&mut d.hwnd, std::ptr::null_mut()), std::mem::replace(&mut d.site, std::ptr::null_mut()))
            };
            if !hwnd.is_null() {
                DestroyWindow(hwnd);
            }
            if !site.is_null() {
                (vtbl::<IUnknownVtbl>(site).release)(site);
            }
            drop(Box::from_raw(ptr));
        }
        n
    }

    unsafe fn place(hwnd: HWND, r: RECT) {
        SetWindowPos(hwnd, std::ptr::null_mut(), r.left, r.top, r.right - r.left, r.bottom - r.top, SWP_NOZORDER | SWP_NOACTIVATE);
    }

    unsafe extern "system" fn ph_set_window(this: *mut c_void, hwnd: HWND, prc: *const RECT) -> HRESULT {
        ffi!(E_FAIL, {
            let p = pv(this, OFF_PH);
            let (child, rect) = {
                let mut d = (*p).data.borrow_mut();
                d.parent = hwnd;
                if !prc.is_null() {
                    d.rect = *prc;
                }
                (d.hwnd, d.rect)
            };
            if !child.is_null() {
                SetParent(child, hwnd);
                place(child, rect);
            }
            S_OK
        })
    }
    unsafe extern "system" fn ph_set_rect(this: *mut c_void, prc: *const RECT) -> HRESULT {
        ffi!(E_FAIL, {
            if prc.is_null() {
                return E_POINTER;
            }
            let p = pv(this, OFF_PH);
            let (child, rect) = {
                let mut d = (*p).data.borrow_mut();
                d.rect = *prc;
                (d.hwnd, d.rect)
            };
            if !child.is_null() {
                place(child, rect);
            }
            S_OK
        })
    }
    unsafe extern "system" fn ph_do_preview(this: *mut c_void) -> HRESULT {
        ffi!(E_FAIL, {
            let p = pv(this, OFF_PH);
            let (bytes, name, parent, rect, bg) = {
                let d = (*p).data.borrow();
                if !d.hwnd.is_null() {
                    return S_OK;
                }
                match &d.bytes {
                    Some(b) => (b.clone(), d.name.clone(), d.parent, d.rect, d.bg),
                    None => return E_UNEXPECTED,
                }
            };
            if parent.is_null() {
                return E_UNEXPECTED;
            }
            let doc = parse(bytes, &name);
            let mut st = ViewState::new(doc, Field::H, 0, 0.0, -60.0, None, false);
            st.bg = bg;
            match winview::create_child(parent, rect, st) {
                Some(h) => {
                    (*p).data.borrow_mut().hwnd = h;
                    S_OK
                }
                None => E_FAIL,
            }
        })
    }
    unsafe extern "system" fn ph_unload(this: *mut c_void) -> HRESULT {
        ffi!(E_FAIL, {
            let p = pv(this, OFF_PH);
            let child = {
                let mut d = (*p).data.borrow_mut();
                d.bytes = None;
                std::mem::replace(&mut d.hwnd, std::ptr::null_mut())
            };
            if !child.is_null() {
                DestroyWindow(child);
            }
            S_OK
        })
    }
    unsafe extern "system" fn ph_set_focus(this: *mut c_void) -> HRESULT {
        ffi!(E_FAIL, {
            let child = (*pv(this, OFF_PH)).data.borrow().hwnd;
            if !child.is_null() {
                SetFocus(child);
            }
            S_OK
        })
    }
    unsafe extern "system" fn ph_query_focus(_this: *mut c_void, phwnd: *mut HWND) -> HRESULT {
        ffi!(E_FAIL, {
            if phwnd.is_null() {
                return E_POINTER;
            }
            *phwnd = GetFocus();
            if (*phwnd).is_null() {
                E_FAIL
            } else {
                S_OK
            }
        })
    }
    unsafe extern "system" fn ph_translate_accelerator(_this: *mut c_void, _msg: *const MSG) -> HRESULT {
        S_FALSE
    }

    unsafe extern "system" fn iws_initialize(this: *mut c_void, stream: *mut c_void, _mode: u32) -> HRESULT {
        ffi!(E_FAIL, {
            let p = pv(this, OFF_IWS);
            match read_stream(stream) {
                Ok((b, name)) => {
                    let mut d = (*p).data.borrow_mut();
                    d.bytes = Some(b);
                    d.name = name;
                    S_OK
                }
                Err(hr) => hr,
            }
        })
    }

    unsafe extern "system" fn site_set_site(this: *mut c_void, punk: *mut c_void) -> HRESULT {
        ffi!(E_FAIL, {
            let p = pv(this, OFF_SITE);
            if !punk.is_null() {
                (vtbl::<IUnknownVtbl>(punk).add_ref)(punk);
            }
            let old = std::mem::replace(&mut (*p).data.borrow_mut().site, punk);
            if !old.is_null() {
                (vtbl::<IUnknownVtbl>(old).release)(old);
            }
            S_OK
        })
    }
    unsafe extern "system" fn site_get_site(this: *mut c_void, riid: *const GUID, ppv: *mut *mut c_void) -> HRESULT {
        ffi!(E_FAIL, {
            if ppv.is_null() {
                return E_POINTER;
            }
            let site = (*pv(this, OFF_SITE)).data.borrow().site;
            if site.is_null() {
                *ppv = std::ptr::null_mut();
                return E_FAIL;
            }
            (vtbl::<IUnknownVtbl>(site).query_interface)(site, riid, ppv)
        })
    }

    unsafe extern "system" fn ow_get_window(this: *mut c_void, phwnd: *mut HWND) -> HRESULT {
        ffi!(E_FAIL, {
            if phwnd.is_null() {
                return E_POINTER;
            }
            let child = (*pv(this, OFF_OW)).data.borrow().hwnd;
            *phwnd = child;
            if child.is_null() {
                E_FAIL
            } else {
                S_OK
            }
        })
    }
    unsafe extern "system" fn ow_csh(_this: *mut c_void, _f: BOOL) -> HRESULT {
        E_NOTIMPL
    }

    unsafe extern "system" fn vis_set_bg(this: *mut c_void, c: COLORREF) -> HRESULT {
        ffi!(E_FAIL, {
            let p = pv(this, OFF_VIS);
            let col = [(c & 0xff) as f32 / 255.0, ((c >> 8) & 0xff) as f32 / 255.0, ((c >> 16) & 0xff) as f32 / 255.0];
            let child = {
                let mut d = (*p).data.borrow_mut();
                d.bg = Some(col);
                d.hwnd
            };
            if !child.is_null() {
                winview::with_state(child, |s| s.bg = Some(col));
                InvalidateRect(child, std::ptr::null(), 0);
            }
            S_OK
        })
    }
    unsafe extern "system" fn vis_set_font(_this: *mut c_void, _f: *const c_void) -> HRESULT {
        S_OK
    }
    unsafe extern "system" fn vis_set_text(_this: *mut c_void, _c: COLORREF) -> HRESULT {
        S_OK
    }

    use windows_sys::Win32::Graphics::Gdi::InvalidateRect;

    static PREVIEW_VTBL: PreviewVtbl = PreviewVtbl {
        base: IUnknownVtbl { query_interface: ph_qi, add_ref: ph_ar, release: ph_rl },
        set_window: ph_set_window,
        set_rect: ph_set_rect,
        do_preview: ph_do_preview,
        unload: ph_unload,
        set_focus: ph_set_focus,
        query_focus: ph_query_focus,
        translate_accelerator: ph_translate_accelerator,
    };
    static PREVIEW_IWS_VTBL: InitStreamVtbl = InitStreamVtbl { base: IUnknownVtbl { query_interface: iws_qi, add_ref: iws_ar, release: iws_rl }, initialize: iws_initialize };
    static PREVIEW_SITE_VTBL: SiteVtbl = SiteVtbl { base: IUnknownVtbl { query_interface: site_qi, add_ref: site_ar, release: site_rl }, set_site: site_set_site, get_site: site_get_site };
    static PREVIEW_OW_VTBL: OleWindowVtbl = OleWindowVtbl { base: IUnknownVtbl { query_interface: ow_qi, add_ref: ow_ar, release: ow_rl }, get_window: ow_get_window, context_sensitive_help: ow_csh };
    static PREVIEW_VIS_VTBL: VisualsVtbl = VisualsVtbl {
        base: IUnknownVtbl { query_interface: vis_qi, add_ref: vis_ar, release: vis_rl },
        set_background_color: vis_set_bg,
        set_font: vis_set_font,
        set_text_color: vis_set_text,
    };

    fn new_preview() -> *mut Preview {
        Box::into_raw(Box::new(Preview {
            v_ph: &PREVIEW_VTBL,
            v_iws: &PREVIEW_IWS_VTBL,
            v_site: &PREVIEW_SITE_VTBL,
            v_ow: &PREVIEW_OW_VTBL,
            v_vis: &PREVIEW_VIS_VTBL,
            refs: AtomicU32::new(1),
            _busy: winview::BusyGuard::new(),
            data: RefCell::new(PreviewData { bytes: None, name: String::new(), parent: std::ptr::null_mut(), rect: RECT { left: 0, top: 0, right: 0, bottom: 0 }, hwnd: std::ptr::null_mut(), site: std::ptr::null_mut(), bg: None }),
        }))
    }

    // ---- thumbnail provider -------------------------------------------------------------------------------

    #[repr(C)]
    struct ThumbVtbl {
        base: IUnknownVtbl,
        get_thumbnail: unsafe extern "system" fn(*mut c_void, u32, *mut HBITMAP, *mut u32) -> HRESULT,
    }

    #[repr(C)]
    struct Thumb {
        v_tp: *const ThumbVtbl,
        v_iws: *const InitStreamVtbl,
        refs: AtomicU32,
        data: RefCell<(Option<Arc<Vec<u8>>>, String)>,
        _busy: winview::BusyGuard,
    }

    unsafe fn th(this: *mut c_void, off: usize) -> *mut Thumb {
        (this as *mut *const c_void).sub(off) as *mut Thumb
    }
    unsafe fn thumb_qi(t: *mut Thumb, riid: *const GUID, ppv: *mut *mut c_void) -> HRESULT {
        if ppv.is_null() || riid.is_null() {
            return E_POINTER;
        }
        let base = t as *mut *const c_void;
        let r = &*riid;
        let off = if eq(r, &IID_IUNKNOWN) || eq(r, &IID_ITHUMBNAILPROVIDER) {
            0
        } else if eq(r, &IID_IINITWITHSTREAM) {
            1
        } else {
            *ppv = std::ptr::null_mut();
            return E_NOINTERFACE;
        };
        (*t).refs.fetch_add(1, Ordering::SeqCst);
        *ppv = base.add(off) as *mut c_void;
        S_OK
    }
    unsafe fn thumb_release(t: *mut Thumb) -> u32 {
        let n = (*t).refs.fetch_sub(1, Ordering::SeqCst).wrapping_sub(1);
        if n == 0 {
            drop(Box::from_raw(t));
        }
        n
    }
    macro_rules! thumb_unknown {
        ($qi:ident, $ar:ident, $rl:ident, $off:expr) => {
            unsafe extern "system" fn $qi(this: *mut c_void, riid: *const GUID, ppv: *mut *mut c_void) -> HRESULT {
                ffi!(E_FAIL, { thumb_qi(th(this, $off), riid, ppv) })
            }
            unsafe extern "system" fn $ar(this: *mut c_void) -> u32 {
                (*th(this, $off)).refs.fetch_add(1, Ordering::SeqCst) + 1
            }
            unsafe extern "system" fn $rl(this: *mut c_void) -> u32 {
                ffi!(0, { thumb_release(th(this, $off)) })
            }
        };
    }
    thumb_unknown!(tp_qi, tp_ar, tp_rl, 0);
    thumb_unknown!(tiws_qi, tiws_ar, tiws_rl, 1);

    unsafe extern "system" fn tp_get(this: *mut c_void, cx: u32, phbmp: *mut HBITMAP, palpha: *mut u32) -> HRESULT {
        ffi!(E_FAIL, {
            if phbmp.is_null() {
                return E_POINTER;
            }
            let t = th(this, 0);
            let (b, name) = {
                let d = (*t).data.borrow();
                match &d.0 {
                    Some(b) => (b.clone(), d.1.clone()),
                    None => return E_UNEXPECTED,
                }
            };
            let Ok(doc) = parse(b, &name) else { return E_FAIL };
            match winview::thumbnail_bitmap(&doc, cx) {
                Some(bmp) => {
                    *phbmp = bmp;
                    if !palpha.is_null() {
                        *palpha = 2; // WTSAT_ARGB
                    }
                    S_OK
                }
                None => E_FAIL,
            }
        })
    }
    unsafe extern "system" fn tiws_initialize(this: *mut c_void, stream: *mut c_void, _mode: u32) -> HRESULT {
        ffi!(E_FAIL, {
            let t = th(this, 1);
            match read_stream(stream) {
                Ok((b, n)) => {
                    *(*t).data.borrow_mut() = (Some(b), n);
                    S_OK
                }
                Err(hr) => hr,
            }
        })
    }
    static THUMB_VTBL: ThumbVtbl = ThumbVtbl { base: IUnknownVtbl { query_interface: tp_qi, add_ref: tp_ar, release: tp_rl }, get_thumbnail: tp_get };
    static THUMB_IWS_VTBL: InitStreamVtbl = InitStreamVtbl { base: IUnknownVtbl { query_interface: tiws_qi, add_ref: tiws_ar, release: tiws_rl }, initialize: tiws_initialize };

    fn new_thumb() -> *mut Thumb {
        Box::into_raw(Box::new(Thumb { v_tp: &THUMB_VTBL, v_iws: &THUMB_IWS_VTBL, refs: AtomicU32::new(1), data: RefCell::new((None, String::new())), _busy: winview::BusyGuard::new() }))
    }

    // ---- class factory --------------------------------------------------------------------------------------

    #[repr(C)]
    struct FactoryVtbl {
        base: IUnknownVtbl,
        create_instance: unsafe extern "system" fn(*mut c_void, *mut c_void, *const GUID, *mut *mut c_void) -> HRESULT,
        lock_server: unsafe extern "system" fn(*mut c_void, BOOL) -> HRESULT,
    }
    #[repr(C)]
    struct Factory {
        vtbl: *const FactoryVtbl,
        thumb: bool,
    }
    unsafe impl Sync for Factory {}

    unsafe extern "system" fn cf_qi(this: *mut c_void, riid: *const GUID, ppv: *mut *mut c_void) -> HRESULT {
        if ppv.is_null() || riid.is_null() {
            return E_POINTER;
        }
        if eq(&*riid, &IID_IUNKNOWN) || eq(&*riid, &IID_ICLASSFACTORY) {
            *ppv = this;
            S_OK
        } else {
            *ppv = std::ptr::null_mut();
            E_NOINTERFACE
        }
    }
    unsafe extern "system" fn cf_ar(_this: *mut c_void) -> u32 {
        2
    }
    unsafe extern "system" fn cf_rl(_this: *mut c_void) -> u32 {
        1
    }
    unsafe extern "system" fn cf_create(this: *mut c_void, outer: *mut c_void, riid: *const GUID, ppv: *mut *mut c_void) -> HRESULT {
        ffi!(E_FAIL, {
            if ppv.is_null() {
                return E_POINTER;
            }
            *ppv = std::ptr::null_mut();
            if !outer.is_null() {
                return CLASS_E_NOAGGREGATION;
            }
            let thumb = (*(this as *const Factory)).thumb;
            if thumb {
                let t = new_thumb();
                let hr = thumb_qi(t, riid, ppv);
                thumb_release(t);
                hr
            } else {
                let p = new_preview();
                let hr = preview_qi(p, riid, ppv);
                preview_release(p);
                hr
            }
        })
    }
    unsafe extern "system" fn cf_lock(_this: *mut c_void, l: BOOL) -> HRESULT {
        if l != 0 {
            winview::BUSY.fetch_add(1, Ordering::SeqCst);
        } else {
            // an unbalanced LockServer(FALSE) must not wrap the counter (the DLL would never unload)
            let _ = winview::BUSY.fetch_update(Ordering::SeqCst, Ordering::SeqCst, |v| Some(v.saturating_sub(1)));
        }
        S_OK
    }
    static FACTORY_VTBL: FactoryVtbl = FactoryVtbl { base: IUnknownVtbl { query_interface: cf_qi, add_ref: cf_ar, release: cf_rl }, create_instance: cf_create, lock_server: cf_lock };
    static FACTORY_PREVIEW: Factory = Factory { vtbl: &FACTORY_VTBL, thumb: false };
    static FACTORY_THUMB: Factory = Factory { vtbl: &FACTORY_VTBL, thumb: true };

    #[no_mangle]
    pub unsafe extern "system" fn DllGetClassObject(rclsid: *const GUID, riid: *const GUID, ppv: *mut *mut c_void) -> HRESULT {
        if ppv.is_null() || rclsid.is_null() {
            return E_POINTER;
        }
        *ppv = std::ptr::null_mut();
        let f: &Factory = if eq(&*rclsid, &CLSID_PREVIEW) {
            &FACTORY_PREVIEW
        } else if eq(&*rclsid, &CLSID_THUMB) {
            &FACTORY_THUMB
        } else {
            return CLASS_E_CLASSNOTAVAILABLE;
        };
        cf_qi(f as *const Factory as *mut c_void, riid, ppv)
    }

    /// unloadable when no preview window, COM object, server lock or background thread is left
    #[no_mangle]
    pub extern "system" fn DllCanUnloadNow() -> HRESULT {
        if winview::busy() == 0 {
            winview::unregister_class();
            S_OK
        } else {
            S_FALSE
        }
    }

    // ---- registration (HKEY_CURRENT_USER, no admin needed) -----------------------------------------------

    /// full path of this DLL (None if Windows cannot tell it, or it does not fit the buffer)
    fn dll_path() -> Option<String> {
        unsafe {
            let mut h: HMODULE = std::ptr::null_mut();
            if windows_sys::Win32::System::LibraryLoader::GetModuleHandleExW(
                windows_sys::Win32::System::LibraryLoader::GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS | windows_sys::Win32::System::LibraryLoader::GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,
                dll_path as *const () as PCWSTR,
                &mut h,
            ) == 0
                || h.is_null()
            {
                return None;
            }
            let mut buf = vec![0u16; 32768];
            let n = windows_sys::Win32::System::LibraryLoader::GetModuleFileNameW(h, buf.as_mut_ptr(), buf.len() as u32) as usize;
            if n == 0 || n >= buf.len() {
                return None;
            }
            Some(String::from_utf16_lossy(&buf[..n]))
        }
    }

    fn set_value(key: &str, name: Option<&str>, value: &str) -> bool {
        unsafe {
            let mut hk: HKEY = std::ptr::null_mut();
            let k = wide(key);
            if RegCreateKeyExW(HKEY_CURRENT_USER, k.as_ptr(), 0, std::ptr::null(), REG_OPTION_NON_VOLATILE, KEY_WRITE, std::ptr::null(), &mut hk, std::ptr::null_mut()) != 0 {
                return false;
            }
            let v = wide(value);
            let nm = name.map(wide);
            let r = RegSetValueExW(hk, nm.as_ref().map(|n| n.as_ptr()).unwrap_or(std::ptr::null()), 0, REG_SZ, v.as_ptr() as *const u8, (v.len() * 2) as u32);
            RegCloseKey(hk);
            r == 0
        }
    }

    fn delete_tree(key: &str) {
        unsafe {
            let k = wide(key);
            RegDeleteTreeW(HKEY_CURRENT_USER, k.as_ptr());
            RegDeleteKeyW(HKEY_CURRENT_USER, k.as_ptr());
        }
    }

    fn delete_value(key: &str, name: &str) {
        unsafe {
            let mut hk: HKEY = std::ptr::null_mut();
            let k = wide(key);
            if RegOpenKeyExW(HKEY_CURRENT_USER, k.as_ptr(), 0, KEY_WRITE, &mut hk) == 0 {
                let n = wide(name);
                RegDeleteValueW(hk, n.as_ptr());
                RegCloseKey(hk);
            }
        }
    }

    const SHELLEX_PREVIEW: &str = "{8895b1c6-b41f-4c1c-a562-0d564250836f}";
    const SHELLEX_THUMB: &str = "{e357fccd-a995-4576-b01f-234630154e96}";
    const PREVHOST_APPID: &str = "{6d2b5079-2f0b-48dd-ab7f-97cec514d30b}";

    fn ext_roots(ext: &str) -> [String; 2] {
        [format!("Software\\Classes\\{ext}"), format!("Software\\Classes\\SystemFileAssociations\\{ext}")]
    }

    #[no_mangle]
    pub extern "system" fn DllRegisterServer() -> HRESULT {
        std::panic::catch_unwind(register).unwrap_or(SELFREG_E_CLASS)
    }

    fn register() -> HRESULT {
        let Some(dll) = dll_path() else { return SELFREG_E_CLASS };
        let p = guid_str(&CLSID_PREVIEW);
        let t = guid_str(&CLSID_THUMB);
        let mut ok = true;
        let ck = format!("Software\\Classes\\CLSID\\{p}");
        ok &= set_value(&ck, None, "MemRBCV Preview Handler");
        ok &= set_value(&ck, Some("DisplayName"), "MemRBC shape (3D)");
        ok &= set_value(&ck, Some("AppID"), PREVHOST_APPID);
        ok &= set_value(&format!("{ck}\\InprocServer32"), None, &dll);
        ok &= set_value(&format!("{ck}\\InprocServer32"), Some("ThreadingModel"), "Apartment");
        let tk = format!("Software\\Classes\\CLSID\\{t}");
        ok &= set_value(&tk, None, "MemRBCV Thumbnail Provider");
        ok &= set_value(&format!("{tk}\\InprocServer32"), None, &dll);
        ok &= set_value(&format!("{tk}\\InprocServer32"), Some("ThreadingModel"), "Apartment");
        ok &= set_value("Software\\Microsoft\\Windows\\CurrentVersion\\PreviewHandlers", Some(&p), "MemRBCV Preview Handler");
        // "View with MemRBCV" context menu entry when the viewer exe lies next to the DLL
        let exe = std::path::Path::new(&dll).with_file_name("memrbcv-view.exe");
        if exe.exists() {
            // the entry Explorer uses for "Open with -> memrbcv-view.exe" (also when chosen as default app):
            // point it to this copy, so double-click keeps working after the folder was moved
            let app = "Software\\Classes\\Applications\\memrbcv-view.exe";
            ok &= set_value(&format!("{app}\\shell\\open\\command"), None, &format!("\"{}\" \"%1\"", exe.display()));
            ok &= set_value(app, Some("FriendlyAppName"), "MemRBCV viewer");
            // launcher file type (.memrbcv): a plain desktop file with the viewer icon and no shortcut arrow;
            // double click starts the viewer, files dropped on it are opened (exe drop handler)
            let lk = "Software\\Classes\\MemRBCV.Launcher";
            ok &= set_value("Software\\Classes\\.memrbcv", None, "MemRBCV.Launcher");
            ok &= set_value(lk, None, "MemRBCV viewer");
            ok &= set_value(lk, Some("FriendlyTypeName"), "MemRBCV viewer launcher");
            ok &= set_value(lk, Some("NeverShowExt"), "");
            ok &= set_value(&format!("{lk}\\DefaultIcon"), None, &format!("{},0", exe.display()));
            ok &= set_value(&format!("{lk}\\shell\\open\\command"), None, &format!("\"{}\" \"%1\" %*", exe.display()));
            ok &= set_value(&format!("{lk}\\shellex\\DropHandler"), None, "{86C86720-42A0-1069-A2E8-08002B30309D}");
            let icon = format!("{},0", exe.display());
            ok &= set_value(&format!("{app}\\DefaultIcon"), None, &icon);
            // own file type for the qs2 formats (R's .rds / .RData associations are left alone):
            // icon of the viewer, double click opens the viewer
            let progid = "MemRBCV.ShapeFile";
            let pk = format!("Software\\Classes\\{progid}");
            ok &= set_value(&pk, None, "MemRBC shape file");
            ok &= set_value(&pk, Some("FriendlyTypeName"), "MemRBC shape file");
            ok &= set_value(&format!("{pk}\\DefaultIcon"), None, &icon);
            ok &= set_value(&format!("{pk}\\shell\\open\\command"), None, &format!("\"{}\" \"%1\"", exe.display()));
            for ext in QS2_EXTENSIONS {
                ok &= set_value(&format!("Software\\Classes\\{ext}"), None, progid);
                ok &= set_value(&format!("Software\\Classes\\{ext}\\OpenWithProgids"), Some(progid), "");
            }
            for ext in EXTENSIONS {
                ok &= set_value(&format!("{app}\\SupportedTypes"), Some(ext), "");
                ok &= set_value(&format!("Software\\Classes\\{ext}\\OpenWithList\\memrbcv-view.exe"), None, "");
            }
        }
        for ext in EXTENSIONS {
            for root in ext_roots(ext) {
                ok &= set_value(&format!("{root}\\shellex\\{SHELLEX_PREVIEW}"), None, &p);
                ok &= set_value(&format!("{root}\\shellex\\{SHELLEX_THUMB}"), None, &t);
            }
            if exe.exists() {
                let verb = format!("Software\\Classes\\SystemFileAssociations\\{ext}\\shell\\MemRBCV");
                ok &= set_value(&verb, None, "View with MemRBCV");
                ok &= set_value(&verb, Some("Icon"), &format!("\"{}\"", exe.display()));
                ok &= set_value(&format!("{verb}\\command"), None, &format!("\"{}\" \"%1\"", exe.display()));
            }
        }
        unsafe {
            SHChangeNotify(SHCNE_ASSOCCHANGED as i32, SHCNF_IDLIST, std::ptr::null(), std::ptr::null());
        }
        if ok {
            S_OK
        } else {
            SELFREG_E_CLASS
        }
    }

    #[no_mangle]
    pub extern "system" fn DllUnregisterServer() -> HRESULT {
        std::panic::catch_unwind(unregister).unwrap_or(SELFREG_E_CLASS)
    }

    fn unregister() -> HRESULT {
        let p = guid_str(&CLSID_PREVIEW);
        let t = guid_str(&CLSID_THUMB);
        delete_tree(&format!("Software\\Classes\\CLSID\\{p}"));
        delete_tree(&format!("Software\\Classes\\CLSID\\{t}"));
        delete_value("Software\\Microsoft\\Windows\\CurrentVersion\\PreviewHandlers", &p);
        delete_tree("Software\\Classes\\Applications\\memrbcv-view.exe");
        delete_tree("Software\\Classes\\MemRBCV.ShapeFile");
        delete_tree("Software\\Classes\\MemRBCV.Launcher");
        delete_tree("Software\\Classes\\.memrbcv");
        for ext in QS2_EXTENSIONS {
            delete_value(&format!("Software\\Classes\\{ext}"), "");
            delete_value(&format!("Software\\Classes\\{ext}\\OpenWithProgids"), "MemRBCV.ShapeFile");
        }
        for ext in EXTENSIONS {
            for root in ext_roots(ext) {
                delete_tree(&format!("{root}\\shellex\\{SHELLEX_PREVIEW}"));
                delete_tree(&format!("{root}\\shellex\\{SHELLEX_THUMB}"));
            }
            delete_tree(&format!("Software\\Classes\\SystemFileAssociations\\{ext}\\shell\\MemRBCV"));
            delete_tree(&format!("Software\\Classes\\{ext}\\OpenWithList\\memrbcv-view.exe"));
        }
        unsafe {
            SHChangeNotify(SHCNE_ASSOCCHANGED as i32, SHCNF_IDLIST, std::ptr::null(), std::ptr::null());
        }
        S_OK
    }
}
