// Test host: loads memrbcv_preview.dll like Explorer (prevhost) does and shows the preview in a window,
// then writes a thumbnail as BMP.  usage: host_test.exe dll file [thumb.bmp]
#define COBJMACROS
#include <windows.h>
#include <shlwapi.h>
#include <shobjidl.h>
#include <thumbcache.h>
#include <propsys.h>
#include <stdio.h>

static const CLSID CLSID_P = {0x7c3a2e51,0x9b4d,0x4f6a,{0x8e,0x21,0x3d,0x5b,0x6c,0x7a,0x8f,0x91}};
static const CLSID CLSID_T = {0x7c3a2e52,0x9b4d,0x4f6a,{0x8e,0x21,0x3d,0x5b,0x6c,0x7a,0x8f,0x91}};
static const IID IID_IPH = {0x8895b1c6,0xb41f,0x4c1c,{0xa5,0x62,0x0d,0x56,0x42,0x50,0x83,0x6f}};
static const IID IID_IIWS = {0xb824b49d,0x22ac,0x4161,{0xac,0x8a,0x99,0x16,0xe8,0xfa,0x3f,0x7f}};
static const IID IID_ITP = {0xe357fccd,0xa995,0x4576,{0xb0,0x1f,0x23,0x46,0x30,0x15,0x4e,0x96}};
static const IID IID_IPHV = {0x196bf9a5,0xb346,0x4ef0,{0xaa,0x1e,0x5d,0xcd,0xb7,0x67,0x68,0xb1}};
static const IID IID_ICF = {0x00000001,0,0,{0xc0,0,0,0,0,0,0,0x46}};

typedef HRESULT (WINAPI *GCO)(REFCLSID, REFIID, void**);
static LRESULT CALLBACK wp(HWND h, UINT m, WPARAM w, LPARAM l) { if (m == WM_DESTROY) PostQuitMessage(0); return DefWindowProcW(h, m, w, l); }

int main(int argc, char** argv) {
    if (argc < 3) return 2;
    CoInitializeEx(NULL, COINIT_APARTMENTTHREADED);
    HMODULE dll = LoadLibraryA(argv[1]);
    if (!dll) { printf("LoadLibrary failed %lu\n", GetLastError()); return 1; }
    GCO gco = (GCO)GetProcAddress(dll, "DllGetClassObject");
    IClassFactory* cf = NULL;
    HRESULT hr = gco(&CLSID_P, &IID_ICF, (void**)&cf); printf("GetClassObject %08lx\n", hr);
    IInitializeWithStream* iws = NULL;
    hr = cf->lpVtbl->CreateInstance(cf, NULL, &IID_IIWS, (void**)&iws); printf("CreateInstance %08lx\n", hr);
    wchar_t wf[1024]; MultiByteToWideChar(CP_UTF8, 0, argv[2], -1, wf, 1024);
    IStream* st = NULL; hr = SHCreateStreamOnFileEx(wf, STGM_READ, 0, FALSE, NULL, &st); printf("stream %08lx\n", hr);
    hr = iws->lpVtbl->Initialize(iws, st, STGM_READ); printf("Initialize %08lx\n", hr);
    IPreviewHandler* ph = NULL; hr = iws->lpVtbl->QueryInterface(iws, &IID_IPH, (void**)&ph); printf("QI IPreviewHandler %08lx\n", hr);
    void* vis = NULL; hr = ph->lpVtbl->QueryInterface(ph, &IID_IPHV, (void**)&vis); printf("QI Visuals %08lx\n", hr);
    if (vis) { typedef HRESULT (WINAPI *SBC)(void*, COLORREF); typedef ULONG (WINAPI *REL)(void*); if (argc > 4 && argv[4][0] == 'd') ((SBC)(*(void***)vis)[3])(vis, RGB(32, 32, 36)); ((REL)(*(void***)vis)[2])(vis); }
    WNDCLASSW wc = {0}; wc.lpfnWndProc = wp; wc.hInstance = GetModuleHandle(NULL); wc.lpszClassName = L"host"; RegisterClassW(&wc);
    int W = argc > 6 ? atoi(argv[5]) : 640, H = argc > 6 ? atoi(argv[6]) : 520; HWND h = CreateWindowW(L"host", L"preview host", WS_OVERLAPPEDWINDOW | WS_VISIBLE, 0, 0, W, H, NULL, NULL, wc.hInstance, NULL);
    RECT rc; GetClientRect(h, &rc);
    hr = ph->lpVtbl->SetWindow(ph, h, &rc); printf("SetWindow %08lx\n", hr);
    hr = ph->lpVtbl->DoPreview(ph); printf("DoPreview %08lx\n", hr);
    rc.right -= 40; hr = ph->lpVtbl->SetRect(ph, &rc); printf("SetRect %08lx\n", hr);
    DWORD t0 = GetTickCount(); MSG msg;
    while (GetTickCount() - t0 < 6000) { while (PeekMessageW(&msg, NULL, 0, 0, PM_REMOVE)) { TranslateMessage(&msg); DispatchMessageW(&msg); } Sleep(20); }
    printf("screenshot-now\n"); fflush(stdout);
    t0 = GetTickCount();
    while (GetTickCount() - t0 < 4000) { while (PeekMessageW(&msg, NULL, 0, 0, PM_REMOVE)) { TranslateMessage(&msg); DispatchMessageW(&msg); } Sleep(20); }
    hr = ph->lpVtbl->Unload(ph); printf("Unload %08lx\n", hr);
    ph->lpVtbl->Release(ph); iws->lpVtbl->Release(iws); cf->lpVtbl->Release(cf);
    // thumbnail
    IClassFactory* cf2 = NULL; hr = gco(&CLSID_T, &IID_ICF, (void**)&cf2);
    IInitializeWithStream* iws2 = NULL; hr = cf2->lpVtbl->CreateInstance(cf2, NULL, &IID_IIWS, (void**)&iws2); printf("thumb CreateInstance %08lx\n", hr);
    IStream* st2 = NULL; SHCreateStreamOnFileEx(wf, STGM_READ, 0, FALSE, NULL, &st2);
    hr = iws2->lpVtbl->Initialize(iws2, st2, STGM_READ);
    IThumbnailProvider* tp = NULL; hr = iws2->lpVtbl->QueryInterface(iws2, &IID_ITP, (void**)&tp); printf("QI thumb %08lx\n", hr);
    HBITMAP bmp = NULL; WTS_ALPHATYPE at; hr = tp->lpVtbl->GetThumbnail(tp, 256, &bmp, &at); printf("GetThumbnail %08lx alpha %d\n", hr, (int)at);
    if (bmp && argc > 3) {
        BITMAP b; GetObject(bmp, sizeof b, &b); printf("thumb %ldx%ld %d bpp\n", b.bmWidth, b.bmHeight, b.bmBitsPixel);
        FILE* f = fopen(argv[3], "wb"); int n = b.bmWidth * b.bmHeight * 4;
        BITMAPFILEHEADER fh = {0x4D42, sizeof(fh) + sizeof(BITMAPINFOHEADER) + n, 0, 0, sizeof(fh) + sizeof(BITMAPINFOHEADER)};
        BITMAPINFOHEADER ih = {sizeof ih, b.bmWidth, -b.bmHeight, 1, 32, BI_RGB};
        fwrite(&fh, sizeof fh, 1, f); fwrite(&ih, sizeof ih, 1, f); fwrite(b.bmBits, n, 1, f); fclose(f);
    }
    tp->lpVtbl->Release(tp); iws2->lpVtbl->Release(iws2); cf2->lpVtbl->Release(cf2); if (bmp) DeleteObject(bmp);
    HRESULT (WINAPI *cun)(void) = (void*)GetProcAddress(dll, "DllCanUnloadNow");
    for (int k = 0; k < 300 && cun() != S_OK; k++) { MSG m2; while (PeekMessageW(&m2, NULL, 0, 0, PM_REMOVE)) DispatchMessageW(&m2); Sleep(100); }
    printf("DllCanUnloadNow %08lx\n", cun()); fflush(stdout);
    HRESULT (WINAPI *reg)(void) = (void*)GetProcAddress(dll, "DllRegisterServer"); hr = reg(); printf("DllRegisterServer %08lx\n", hr);
    return 0;
}
