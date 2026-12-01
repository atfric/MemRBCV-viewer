//! Reader for R's serialization format (saveRDS / save / qs2::qs_save) without R.
//!
//! Supports XDR ("X\n") and native little-endian binary ("B\n") streams, format versions 2 and 3,
//! reference tables, environments, closures, byte code (skipped structurally), and the common
//! ALTREP classes (compact sequences, deferred strings, wrappers).

use std::rc::Rc;

pub type RObj = Rc<RNode>;

#[derive(Debug, Clone)]
pub enum RVal {
    Null,
    Sym(String),
    Char(Option<String>),
    Lgl(Vec<i32>),
    Int(Vec<i32>),
    Real(Vec<f64>),
    Cplx(Vec<(f64, f64)>),
    Str(Vec<Option<String>>),
    List(Vec<RObj>),
    /// pairlist-like objects (LISTSXP, LANGSXP, CLOSXP, ...): kind = SEXPTYPE
    Pair(u32, Vec<(Option<String>, RObj)>),
    Raw(Vec<u8>),
    Env(usize),
    S4,
    Other(&'static str),
}

#[derive(Debug, Clone)]
pub struct RNode {
    pub val: RVal,
    pub attr: Vec<(String, RObj)>,
}

pub const NA_INTEGER: i32 = i32::MIN;

impl RNode {
    pub fn new(val: RVal) -> RObj {
        Rc::new(RNode { val, attr: Vec::new() })
    }
    pub fn attr(&self, name: &str) -> Option<&RObj> {
        self.attr.iter().find(|(n, _)| n == name).map(|(_, v)| v)
    }
    pub fn class(&self) -> Vec<String> {
        self.attr("class").map(|c| c.strings()).unwrap_or_default()
    }
    pub fn inherits(&self, cls: &[&str]) -> bool {
        let c = self.class();
        c.iter().any(|x| cls.contains(&x.as_str()))
    }
    pub fn len(&self) -> usize {
        match &self.val {
            RVal::Null => 0,
            RVal::Lgl(v) | RVal::Int(v) => v.len(),
            RVal::Real(v) => v.len(),
            RVal::Cplx(v) => v.len(),
            RVal::Str(v) => v.len(),
            RVal::List(v) => v.len(),
            RVal::Pair(_, v) => v.len(),
            RVal::Raw(v) => v.len(),
            _ => 1,
        }
    }
    pub fn is_numeric(&self) -> bool {
        matches!(self.val, RVal::Real(_) | RVal::Int(_)) && !self.inherits(&["factor"])
    }
    pub fn is_list(&self) -> bool {
        matches!(self.val, RVal::List(_) | RVal::Pair(2, _))
    }
    pub fn is_null(&self) -> bool {
        matches!(self.val, RVal::Null)
    }
    /// numeric values (logical / integer NA -> NaN)
    pub fn num(&self) -> Option<Vec<f64>> {
        match &self.val {
            RVal::Real(v) => Some(v.clone()),
            RVal::Int(v) | RVal::Lgl(v) => {
                Some(v.iter().map(|&x| if x == NA_INTEGER { f64::NAN } else { x as f64 }).collect())
            }
            _ => None,
        }
    }
    pub fn num1(&self) -> Option<f64> {
        self.num().and_then(|v| v.first().copied())
    }
    pub fn strings(&self) -> Vec<String> {
        match &self.val {
            RVal::Str(v) => v.iter().map(|s| s.clone().unwrap_or_else(|| "NA".into())).collect(),
            RVal::Sym(s) => vec![s.clone()],
            RVal::Char(s) => vec![s.clone().unwrap_or_else(|| "NA".into())],
            _ => Vec::new(),
        }
    }
    pub fn dim(&self) -> Option<Vec<usize>> {
        self.attr("dim").and_then(|d| d.num()).map(|v| v.iter().map(|&x| x as usize).collect())
    }
    pub fn names(&self) -> Vec<String> {
        if let RVal::Pair(_, items) = &self.val {
            return items.iter().map(|(t, _)| t.clone().unwrap_or_default()).collect();
        }
        self.attr("names").map(|n| n.strings()).unwrap_or_default()
    }
    pub fn elements(&self) -> Vec<RObj> {
        match &self.val {
            RVal::List(v) => v.clone(),
            RVal::Pair(_, v) => v.iter().map(|(_, o)| o.clone()).collect(),
            _ => Vec::new(),
        }
    }
    /// R's `x$name` on lists: exact match first, then a unique partial match
    pub fn get(&self, name: &str) -> Option<RObj> {
        if !self.is_list() {
            return None;
        }
        let nms = self.names();
        let el = self.elements();
        if let Some(i) = nms.iter().position(|n| n == name) {
            return el.get(i).cloned();
        }
        let part: Vec<usize> = nms.iter().enumerate().filter(|(_, n)| n.starts_with(name)).map(|(i, _)| i).collect();
        if part.len() == 1 {
            return el.get(part[0]).cloned();
        }
        None
    }
    /// list element by exact name (no partial matching)
    pub fn get_exact(&self, name: &str) -> Option<RObj> {
        if !self.is_list() {
            return None;
        }
        let i = self.names().iter().position(|n| n == name)?;
        self.elements().get(i).cloned()
    }

    /// nested access: obj.path(&["basis", "L"])
    pub fn path(&self, p: &[&str]) -> Option<RObj> {
        let mut cur = self.get(p[0])?;
        for k in &p[1..] {
            cur = cur.get(k)?;
        }
        Some(cur)
    }
    pub fn type_name(&self) -> &'static str {
        match &self.val {
            RVal::Null => "NULL",
            RVal::Sym(_) => "symbol",
            RVal::Char(_) => "char",
            RVal::Lgl(_) => "logical",
            RVal::Int(_) => "integer",
            RVal::Real(_) => "double",
            RVal::Cplx(_) => "complex",
            RVal::Str(_) => "character",
            RVal::List(_) => "list",
            RVal::Pair(2, _) => "pairlist",
            RVal::Pair(3, _) => "closure",
            RVal::Pair(6, _) => "language",
            RVal::Pair(5, _) => "promise",
            RVal::Pair(_, _) => "pairlist",
            RVal::Raw(_) => "raw",
            RVal::Env(_) => "environment",
            RVal::S4 => "S4",
            RVal::Other(s) => s,
        }
    }
}

/// Short str()-like description of an R object (depth-limited)
pub fn describe(o: &RObj, depth: usize, max_items: usize, indent: &str, out: &mut String) {
    let cls = o.class();
    let head = {
        let mut s = String::from(o.type_name());
        if let Some(d) = o.dim() {
            s += &format!(" [{}]", d.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" x "));
        } else if !matches!(o.val, RVal::Env(_) | RVal::Null | RVal::S4 | RVal::Other(_)) {
            s += &format!(" ({})", o.len());
        }
        if !cls.is_empty() {
            s += &format!(" <{}>", cls.join("/"));
        }
        match &o.val {
            RVal::Real(v) if o.dim().is_none() && !v.is_empty() => {
                s += &format!(": {}", v.iter().take(5).map(|x| fmt_g(*x)).collect::<Vec<_>>().join(" "));
                if v.len() > 5 { s += " ..." }
            }
            RVal::Int(v) | RVal::Lgl(v) if o.dim().is_none() && !v.is_empty() && !o.inherits(&["factor"]) => {
                let lg = matches!(o.val, RVal::Lgl(_));
                s += &format!(": {}", v.iter().take(8).map(|&x| if x == NA_INTEGER { "NA".into() } else if lg { if x != 0 { "TRUE".into() } else { "FALSE".into() } } else { x.to_string() }).collect::<Vec<_>>().join(" "));
                if v.len() > 8 { s += " ..." }
            }
            RVal::Str(v) if !v.is_empty() => {
                let t: Vec<String> = v.iter().take(3).map(|x| match x { Some(x) => format!("\"{}\"", trunc(x, 50)), None => "NA".into() }).collect();
                s += &format!(": {}", t.join(" "));
                if v.len() > 3 { s += " ..." }
            }
            _ => {}
        }
        s
    };
    out.push_str(&head);
    out.push('\n');
    if depth == 0 || !o.is_list() {
        return;
    }
    let nms = o.names();
    let el = o.elements();
    for (i, e) in el.iter().enumerate() {
        if i >= max_items {
            out.push_str(&format!("{indent}  ... {} more\n", el.len() - max_items));
            break;
        }
        let nm = nms.get(i).filter(|s| !s.is_empty()).cloned().unwrap_or_else(|| format!("[[{}]]", i + 1));
        out.push_str(&format!("{indent} ${nm}: "));
        describe(e, depth - 1, max_items, &format!("{indent}  "), out);
    }
}

fn trunc(s: &str, n: usize) -> String {
    if s.chars().count() > n { format!("{}...", s.chars().take(n).collect::<String>()) } else { s.to_string() }
}

/// `x` with `sig` significant figures (fixed point; scientific for very large or small magnitudes)
pub fn fmt_sig(x: f64, sig: usize) -> String {
    if !x.is_finite() || x == 0.0 {
        return format!("{x}");
    }
    let mag = x.abs().log10().floor() as i32;
    if mag >= sig as i32 || mag < -4 {
        return format!("{:.*e}", sig.saturating_sub(1), x);
    }
    let dec = (sig as i32 - 1 - mag).max(0) as usize;
    format!("{:.*}", dec, x)
}

pub fn fmt_g(x: f64) -> String {
    if x.is_nan() { return "NA".into() }
    if x == 0.0 { return "0".into() }
    let a = x.abs();
    if (1e-4..1e6).contains(&a) {
        let s = format!("{:.6}", x);
        let s = s.trim_end_matches('0').trim_end_matches('.').to_string();
        // limit to ~6 significant digits
        let digits = 6i32 - (a.log10().floor() as i32) - 1;
        if digits >= 0 { let s2 = format!("{:.*}", digits as usize, x); return s2.trim_end_matches('0').trim_end_matches('.').to_string() }
        s
    } else {
        format!("{:.5e}", x)
    }
}

// ------------------------------------------------------------------------------------------------
// stream reader

pub struct Unserializer<'a> {
    d: &'a [u8],
    p: usize,
    pub xdr: bool,
    refs: Vec<RObj>,
    n_env: usize,
    depth: usize,
    /// byte offset (in the stream) of the data of every double, integer and logical vector read, keyed by its
    /// node address
    pub reals: std::collections::HashMap<usize, usize>,
    /// positions of lists, character vectors and symbols, to add elements to a list when writing back
    pub layout: Layout,
    pub version: i32,
    pub writer_version: String,
    pub encoding: String,
}

type Res<T> = Result<T, String>;

const NILVALUE: u32 = 254;
const REFSXP: u32 = 255;

impl<'a> Unserializer<'a> {
    pub fn new(d: &'a [u8]) -> Res<Self> {
        if d.len() < 2 {
            return Err("stream too short".into());
        }
        let xdr = match &d[0..2] {
            b"X\n" => true,
            b"B\n" => false,
            b"A\n" => return Err("ASCII serialization (ascii = TRUE) is not supported".into()),
            _ => return Err("not an R serialization stream".into()),
        };
        let mut u = Unserializer { d, p: 2, xdr, refs: Vec::new(), n_env: 0, depth: 0, reals: std::collections::HashMap::new(), layout: Layout::default(), version: 0, writer_version: String::new(), encoding: String::new() };
        u.version = u.int()?;
        let wv = u.int()?;
        let _minv = u.int()?;
        u.writer_version = format!("{}.{}.{}", wv / 65536, (wv % 65536) / 256, wv % 256);
        if u.version == 3 {
            let n = u.int()? as usize;
            u.encoding = String::from_utf8_lossy(u.bytes(n)?).into_owned();
        } else if u.version != 2 {
            return Err(format!("unsupported serialization version {}", u.version));
        }
        Ok(u)
    }

    fn bytes(&mut self, n: usize) -> Res<&'a [u8]> {
        if self.p + n > self.d.len() {
            return Err("unexpected end of data".into());
        }
        let s = &self.d[self.p..self.p + n];
        self.p += n;
        Ok(s)
    }
    fn int(&mut self) -> Res<i32> {
        let b = self.bytes(4)?;
        let a = [b[0], b[1], b[2], b[3]];
        Ok(if self.xdr { i32::from_be_bytes(a) } else { i32::from_le_bytes(a) })
    }
    fn dbl(&mut self) -> Res<f64> {
        let b = self.bytes(8)?;
        let mut a = [0u8; 8];
        a.copy_from_slice(b);
        Ok(if self.xdr { f64::from_be_bytes(a) } else { f64::from_le_bytes(a) })
    }
    fn length(&mut self) -> Res<usize> {
        let n = self.int()?;
        if n == -1 {
            let hi = self.int()? as u32 as u64;
            let lo = self.int()? as u32 as u64;
            let l = (hi << 32) + lo;
            if l as usize > self.d.len() * 8 {
                return Err("implausible vector length".into());
            }
            return Ok(l as usize);
        }
        if n < 0 {
            return Err("negative length".into());
        }
        Ok(n as usize)
    }
    fn ints(&mut self, n: usize) -> Res<Vec<i32>> {
        if self.p + 4 * n > self.d.len() {
            return Err("unexpected end of data".into());
        }
        (0..n).map(|_| self.int()).collect()
    }
    fn dbls(&mut self, n: usize) -> Res<Vec<f64>> {
        if self.p + 8 * n > self.d.len() {
            return Err("unexpected end of data".into());
        }
        (0..n).map(|_| self.dbl()).collect()
    }
    fn string_vec(&mut self) -> Res<Vec<Option<String>>> {
        if self.int()? != 0 {
            return Err("names in persistent strings are not supported".into());
        }
        let n = self.int()? as usize;
        let mut v = Vec::with_capacity(n.min(1 << 20));
        for _ in 0..n {
            let o = self.item()?;
            v.push(match &o.val { RVal::Char(s) => s.clone(), _ => None });
        }
        Ok(v)
    }

    pub fn read(&mut self) -> Res<RObj> {
        self.item()
    }

    fn item(&mut self) -> Res<RObj> {
        let flags = self.int()? as u32;
        self.item_flags(flags, 0)
    }

    fn item_flags(&mut self, flags: u32, depth: usize) -> Res<RObj> {
        if self.depth > 400 {
            return Err("nesting too deep".into());
        }
        self.depth += 1;
        let r = self.item_flags_inner(flags, depth);
        self.depth -= 1;
        r
    }

    fn item_flags_inner(&mut self, flags: u32, depth: usize) -> Res<RObj> {
        let ty = flags & 0xff;
        let hasattr = flags & (1 << 9) != 0;
        let hastag = flags & (1 << 10) != 0;
        match ty {
            NILVALUE => return Ok(RNode::new(RVal::Null)),
            242 => return Ok(RNode::new(RVal::Other("emptyenv"))),
            241 => return Ok(RNode::new(RVal::Other("baseenv"))),
            253 => return Ok(RNode::new(RVal::Other("globalenv"))),
            252 => return Ok(RNode::new(RVal::Other("unbound"))),
            251 => return Ok(RNode::new(RVal::Other("missingarg"))),
            250 => return Ok(RNode::new(RVal::Other("basenamespace"))),
            REFSXP => {
                let mut i = (flags >> 8) as usize;
                if i == 0 {
                    i = self.int()? as usize;
                }
                return self.refs.get(i.wrapping_sub(1)).cloned().ok_or_else(|| "bad reference index".to_string());
            }
            247 => {
                let _ = self.string_vec()?;
                let o = RNode::new(RVal::Other("persistent"));
                self.refs.push(o.clone());
                return Ok(o);
            }
            1 => {
                let c = self.item()?;
                let name = match &c.val { RVal::Char(Some(s)) => s.clone(), _ => String::new() };
                let o = RNode::new(RVal::Sym(name.clone()));
                self.refs.push(o.clone());
                let idx = self.refs.len();
                self.layout.syms.entry(name).or_insert((idx, self.p));
                return Ok(o);
            }
            248 | 249 => {
                let v = self.string_vec()?;
                let o = RNode::new(RVal::Str(v));
                let o = Rc::new(RNode { val: RVal::Other(if ty == 248 { "package" } else { "namespace" }), attr: vec![("spec".into(), o)] });
                self.refs.push(o.clone());
                return Ok(o);
            }
            4 => {
                let _locked = self.int()?;
                let idx = self.n_env;
                self.n_env += 1;
                let o = RNode::new(RVal::Env(idx));
                self.refs.push(o.clone());
                let _enclos = self.item()?;
                let _frame = self.item()?;
                let _hashtab = self.item()?;
                let _attrib = self.item()?;
                return Ok(o);
            }
            2 | 6 | 3 | 5 | 17 => return self.pairlist(flags, depth),
            _ => {}
        }
        let mut real_off: Option<usize> = None;
        let mut str_span: Option<(usize, usize)> = None;
        let mut list_span: Option<ListSpan> = None;
        let mut node = match ty {
            22 => {
                let o = RNode::new(RVal::Other("externalptr"));
                self.refs.push(o.clone());
                let _prot = self.item()?;
                let _tag = self.item()?;
                RNode { val: RVal::Other("externalptr"), attr: vec![] }
            }
            23 => {
                let o = RNode::new(RVal::Other("weakref"));
                self.refs.push(o);
                RNode { val: RVal::Other("weakref"), attr: vec![] }
            }
            7 | 8 => {
                let n = self.int()? as usize;
                self.bytes(n)?;
                RNode { val: RVal::Other("builtin"), attr: vec![] }
            }
            9 => {
                let n = self.int()?;
                let s = if n == -1 { None } else { Some(String::from_utf8_lossy(self.bytes(n as usize)?).into_owned()) };
                RNode { val: RVal::Char(s), attr: vec![] }
            }
            10 | 13 => {
                let n = self.length()?;
                real_off = Some(self.p);
                let v = self.ints(n)?;
                RNode { val: if ty == 10 { RVal::Lgl(v) } else { RVal::Int(v) }, attr: vec![] }
            }
            14 => {
                let n = self.length()?;
                real_off = Some(self.p);
                RNode { val: RVal::Real(self.dbls(n)?), attr: vec![] }
            }
            15 => {
                let n = self.length()?;
                let v = self.dbls(2 * n)?;
                RNode { val: RVal::Cplx(v.chunks(2).map(|c| (c[0], c[1])).collect()), attr: vec![] }
            }
            16 => {
                let len_off = self.p;
                let n = self.length()?;
                let mut v = Vec::with_capacity(n.min(1 << 20));
                for _ in 0..n {
                    let c = self.item()?;
                    v.push(match &c.val { RVal::Char(s) => s.clone(), _ => None });
                }
                str_span = Some((len_off, self.p));
                RNode { val: RVal::Str(v), attr: vec![] }
            }
            19 | 20 => {
                let len_off = self.p;
                let n = self.length()?;
                let mut v = Vec::with_capacity(n.min(1 << 20));
                let mut elems = Vec::with_capacity(n.min(1 << 16));
                for _ in 0..n {
                    let (start, r0) = (self.p, self.refs.len());
                    let f = self.int()? as u32;
                    v.push(self.item_flags(f, depth + 1)?);
                    elems.push((start, self.p, self.refs.len() - r0));
                }
                if ty == 19 {
                    list_span = Some(ListSpan { len_off, elems, end: self.p });
                }
                RNode { val: if ty == 19 { RVal::List(v) } else { RVal::Other("expression") }, attr: vec![] }
            }
            21 => {
                self.bytecode()?;
                RNode { val: RVal::Other("bytecode"), attr: vec![] }
            }
            24 => {
                let n = self.length()?;
                RNode { val: RVal::Raw(self.bytes(n)?.to_vec()), attr: vec![] }
            }
            25 => RNode { val: RVal::S4, attr: vec![] },
            238 => {
                let info = self.item()?;
                let state = self.item()?;
                let attr = self.item()?;
                let mut n = altrep(&info, &state)?;
                n.attr = pairlist_to_attr(&attr);
                return Ok(Rc::new(n));
            }
            _ => return Err(format!("unsupported SEXP type {ty} in stream")),
        };
        if hasattr {
            let a = self.item()?;
            node.attr = pairlist_to_attr(&a);
        }
        let _ = hastag;
        let rc = Rc::new(node);
        if let Some(o) = real_off {
            self.reals.insert(Rc::as_ptr(&rc) as usize, o);
        }
        if let Some(x) = str_span {
            self.layout.strs.insert(Rc::as_ptr(&rc) as usize, x);
        }
        if let Some(x) = list_span {
            self.layout.lists.insert(Rc::as_ptr(&rc) as usize, x);
        }
        Ok(rc)
    }

    /// pairlist-like cells, read iteratively along the CDR chain
    fn pairlist(&mut self, first_flags: u32, depth: usize) -> Res<RObj> {
        let kind = first_flags & 0xff;
        let mut items: Vec<(Option<String>, RObj)> = Vec::new();
        let mut attr = Vec::new();
        let mut flags = first_flags;
        let mut first = true;
        loop {
            let hasattr = flags & (1 << 9) != 0;
            let hastag = flags & (1 << 10) != 0;
            if hasattr {
                let a = self.item()?;
                if first {
                    attr = pairlist_to_attr(&a);
                }
            }
            let tag = if hastag {
                let t = self.item()?;
                match &t.val { RVal::Sym(s) => Some(s.clone()), RVal::Char(s) => s.clone(), _ => None }
            } else {
                None
            };
            let cf = self.int()? as u32;
            let car = self.item_flags(cf, depth + 1)?;
            items.push((tag, car));
            first = false;
            let next = self.int()? as u32;
            let nt = next & 0xff;
            if nt == kind && matches!(nt, 2 | 6 | 17) {
                flags = next;
                continue;
            }
            if nt == 2 {
                // e.g. LANGSXP followed by LISTSXP arguments
                flags = next;
                continue;
            }
            let cdr = self.item_flags(next, depth + 1)?;
            if !cdr.is_null() {
                items.push((None, cdr));
            }
            break;
        }
        Ok(Rc::new(RNode { val: RVal::Pair(kind, items), attr }))
    }

    fn bytecode(&mut self) -> Res<()> {
        let reps = self.int()?;
        if reps < 0 || reps > 1 << 24 {
            return Err("bad byte code".into());
        }
        self.bc1()
    }
    fn bc1(&mut self) -> Res<()> {
        let _code = self.item()?;
        let n = self.int()?;
        for _ in 0..n {
            let ty = self.int()? as u32;
            match ty {
                21 => self.bc1()?,
                6 | 2 | 244 | 243 | 240 | 239 => self.bclang(ty)?,
                _ => {
                    self.item()?;
                }
            }
        }
        Ok(())
    }
    fn bclang(&mut self, ty: u32) -> Res<()> {
        match ty {
            243 => {
                self.int()?;
            }
            244 | 6 | 2 | 240 | 239 => {
                let mut t = ty;
                if t == 244 {
                    self.int()?;
                    t = self.int()? as u32;
                }
                if t == 240 || t == 239 {
                    self.item()?;
                }
                self.item()?; // tag
                let a = self.int()? as u32;
                self.bclang(a)?;
                let d = self.int()? as u32;
                self.bclang(d)?;
            }
            _ => {
                self.item()?;
            }
        }
        Ok(())
    }
}

fn pairlist_to_attr(a: &RObj) -> Vec<(String, RObj)> {
    match &a.val {
        RVal::Pair(_, items) => items.iter().map(|(t, v)| (t.clone().unwrap_or_default(), v.clone())).collect(),
        _ => Vec::new(),
    }
}

fn altrep(info: &RObj, state: &RObj) -> Res<RNode> {
    let cls = match &info.val {
        RVal::Pair(_, items) if !items.is_empty() => match &items[0].1.val { RVal::Sym(s) => s.clone(), _ => String::new() },
        _ => String::new(),
    };
    let first_of = |s: &RObj| -> Option<RObj> {
        match &s.val {
            RVal::Pair(_, it) => it.first().map(|x| x.1.clone()),
            RVal::List(v) => v.first().cloned(),
            _ => None,
        }
    };
    match cls.as_str() {
        "compact_intseq" | "compact_realseq" => {
            let v = state.num().ok_or("bad compact sequence")?;
            if v.len() < 3 {
                return Err("bad compact sequence".into());
            }
            let (n, n1, inc) = (v[0] as usize, v[1], v[2]);
            if cls == "compact_intseq" {
                Ok(RNode { val: RVal::Int((0..n).map(|i| (n1 + inc * i as f64) as i32).collect()), attr: vec![] })
            } else {
                Ok(RNode { val: RVal::Real((0..n).map(|i| n1 + inc * i as f64).collect()), attr: vec![] })
            }
        }
        "deferred_string" => {
            let arg = first_of(state).ok_or("bad deferred string")?;
            let v: Vec<Option<String>> = match &arg.val {
                RVal::Int(x) => x.iter().map(|&i| if i == NA_INTEGER { None } else { Some(i.to_string()) }).collect(),
                RVal::Real(x) => x.iter().map(|&d| if d.is_nan() { None } else { Some(fmt_r_num(d)) }).collect(),
                RVal::Str(x) => x.clone(),
                _ => return Err("bad deferred string".into()),
            };
            Ok(RNode { val: RVal::Str(v), attr: vec![] })
        }
        c if c.starts_with("wrap_") => {
            let x = first_of(state).ok_or("bad wrapper")?;
            Ok(RNode { val: x.val.clone(), attr: x.attr.clone() })
        }
        other => Err(format!("unsupported ALTREP class '{other}'")),
    }
}

fn fmt_r_num(d: f64) -> String {
    if d == d.trunc() && d.abs() < 1e15 { format!("{}", d as i64) } else { format!("{}", d) }
}

// ------------------------------------------------------------------------------------------------
// containers

#[derive(Debug, Clone)]
pub struct Loaded {
    pub obj: RObj,
    /// the decompressed R serialization stream and its container, to write the object back with changed
    /// coefficients (None for qdata)
    pub source: Option<Source>,
    /// for save() files: object name; others in the file
    pub obj_name: Option<String>,
    pub other_names: Vec<String>,
    pub format: String,
}

#[derive(Clone, Debug)]
pub enum Container {
    /// qs2: original 24 byte header
    Qs2([u8; 24]),
    /// saveRDS with compression gzip / bzip2 / xz / zstd / none
    Rds(&'static str),
    /// save(): compression; the stream starts after the 5 byte RDX2/RDX3 magic
    RData(&'static str),
}

/// where a list (VECSXP) sits in the stream: offset of its length field, per element (start incl. its flags,
/// end, reference-table entries it adds), and the end of the elements (start of its attributes)
#[derive(Clone, Debug, Default)]
pub struct ListSpan {
    pub len_off: usize,
    pub elems: Vec<(usize, usize, usize)>,
    pub end: usize,
}

/// stream positions recorded while reading (keyed by node address, valid while the parsed object lives)
#[derive(Clone, Debug, Default)]
pub struct Layout {
    pub lists: std::collections::HashMap<usize, ListSpan>,
    /// character vectors: (offset of the length field, end)
    pub strs: std::collections::HashMap<usize, (usize, usize)>,
    /// symbols: name -> (reference index, 1-based, of the first occurrence; stream offset after it)
    pub syms: std::collections::HashMap<String, (usize, usize)>,
}

impl Layout {
    fn shifted(&self, d: usize) -> Layout {
        Layout {
            lists: self.lists.iter().map(|(k, l)| (*k, ListSpan { len_off: l.len_off + d, elems: l.elems.iter().map(|e| (e.0 + d, e.1 + d, e.2)).collect(), end: l.end + d })).collect(),
            strs: self.strs.iter().map(|(k, v)| (*k, (v.0 + d, v.1 + d))).collect(),
            syms: self.syms.iter().map(|(k, v)| (k.clone(), (v.0, v.1 + d))).collect(),
        }
    }
}

#[derive(Clone, Debug)]
pub struct Source {
    /// decompressed payload (for RData including the RDX magic)
    pub payload: Vec<u8>,
    pub xdr: bool,
    pub container: Container,
    /// node address -> byte offset of its double data in `payload` (valid while the parsed object lives)
    pub reals: std::collections::HashMap<usize, usize>,
    pub layout: Layout,
}

impl Source {
    /// overwrite doubles in the payload: `elem` = index into the double vector whose data start at `off`
    pub fn put_f64(payload: &mut [u8], off: usize, elem: usize, v: f64, xdr: bool) {
        let p = off + 8 * elem;
        let b = if xdr { v.to_be_bytes() } else { v.to_le_bytes() };
        payload[p..p + 8].copy_from_slice(&b);
    }

    /// file bytes of the (patched) payload in the original container; bzip2 is written as gzip (R detects it)
    pub fn encode(&self, payload: &[u8]) -> Res<Vec<u8>> {
        use std::io::Write;
        let compress = |comp: &str, data: &[u8]| -> Res<Vec<u8>> {
            Ok(match comp {
                "xz" => {
                    let mut out = Vec::new();
                    lzma_rs::xz_compress(&mut std::io::BufReader::new(data), &mut out).map_err(|e| e.to_string())?;
                    out
                }
                "zstd" => ruzstd::encoding::compress_to_vec(data, ruzstd::encoding::CompressionLevel::Fastest),
                "none" => data.to_vec(),
                _ => {
                    let mut z = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::new(6));
                    z.write_all(data).map_err(|e| e.to_string())?;
                    z.finish().map_err(|e| e.to_string())?
                }
            })
        };
        match &self.container {
            Container::Rds(c) | Container::RData(c) => compress(c, payload),
            Container::Qs2(h) => Ok(Self::qs2_bytes(payload, Some(h))),
        }
    }

    /// qs2 file (as qs2::qs_save, format version 1, zstd blocks of at most 1 MiB, no byte shuffle, no checksum) of an
    /// R serialization stream; `header`: header of the original qs2 file to keep its version bytes
    pub fn qs2_bytes(payload: &[u8], header: Option<&[u8; 24]>) -> Vec<u8> {
        let mut hdr = match header {
            Some(h) => *h,
            None => {
                let mut h = [0u8; 24];
                h[..8].copy_from_slice(&[0x0B, 0x0E, 0x0A, 0xC1, 1, 1, 2, 0]);
                h
            }
        };
        {
            {
                hdr[7] = 0; // no byte shuffle
                hdr[16..24].fill(0);
                let mut out = hdr.to_vec();
                for chunk in payload.chunks(1 << 20) {
                    let z = ruzstd::encoding::compress_to_vec(chunk, ruzstd::encoding::CompressionLevel::Fastest);
                    out.extend_from_slice(&(z.len() as u32).to_le_bytes());
                    out.extend_from_slice(&z);
                }
                // checksum as qs2 writes it: XXH3 64-bit of everything after the 24-byte header (block sizes and
                // compressed blocks), 0 replaced by 1 (0 means "no hash"), little endian at byte 16; qs_read
                // validates it (without it R warns "hash not stored")
                let mut h = twox_hash::XxHash3_64::oneshot(&out[24..]);
                if h == 0 {
                    h = 1;
                }
                out[16..24].copy_from_slice(&h.to_le_bytes());
                out
            }
        }
    }
}

/// upper limit of the decompressed size of one file (all blocks together), against decompression bombs; default
/// 2 GiB, lower in the Explorer preview handler ([set_max_decompressed])
static MAX_DECOMPRESSED: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(2 << 30);

pub fn set_max_decompressed(bytes: u64) {
    MAX_DECOMPRESSED.store(bytes, std::sync::atomic::Ordering::Relaxed);
}

pub fn max_decompressed() -> u64 {
    MAX_DECOMPRESSED.load(std::sync::atomic::Ordering::Relaxed)
}

/// read a decompressor to the end, appending to `out`, but never beyond the total limit (bytes already in `out`
/// count): error instead of exhausting memory
fn read_limited(mut r: impl std::io::Read, out: &mut Vec<u8>, what: &str) -> Res<()> {
    use std::io::Read;
    let limit = max_decompressed();
    let room = limit.saturating_sub(out.len() as u64);
    let n = (&mut r).take(room.saturating_add(1)).read_to_end(out).map_err(|e| format!("{what}: {e}"))?;
    if n as u64 > room {
        out.truncate(0);
        return Err(format!("{what}: decompressed data larger than the limit of {} MiB (corrupt file or decompression bomb)", limit >> 20));
    }
    Ok(())
}

/// xz through a size-checking writer (lzma-rs writes into a Write)
struct LimitedWriter<'a> {
    out: &'a mut Vec<u8>,
    limit: u64,
}

impl std::io::Write for LimitedWriter<'_> {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        if self.out.len() as u64 + b.len() as u64 > self.limit {
            return Err(std::io::Error::other("decompressed data larger than the limit"));
        }
        self.out.extend_from_slice(b);
        Ok(b.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

fn decompress(d: &[u8]) -> Res<(Vec<u8>, &'static str)> {
    if d.starts_with(&[0x1f, 0x8b]) {
        let mut out = Vec::new();
        read_limited(flate2::read::MultiGzDecoder::new(d), &mut out, "gzip")?;
        return Ok((out, "gzip"));
    }
    if d.starts_with(b"BZh") {
        let mut out = Vec::new();
        read_limited(bzip2_rs::DecoderReader::new(d), &mut out, "bzip2")?;
        return Ok((out, "bzip2"));
    }
    if d.starts_with(&[0xFD, b'7', b'z', b'X', b'Z', 0]) {
        let mut out = Vec::new();
        let limit = max_decompressed();
        lzma_rs::xz_decompress(&mut std::io::BufReader::new(d), &mut LimitedWriter { out: &mut out, limit }).map_err(|e| format!("xz: {e:?} (limit {} MiB)", limit >> 20))?;
        return Ok((out, "xz"));
    }
    if d.starts_with(&[0x28, 0xB5, 0x2F, 0xFD]) {
        let mut out = Vec::new();
        let dec = ruzstd::decoding::StreamingDecoder::new(d).map_err(|e| format!("zstd: {e}"))?;
        read_limited(dec, &mut out, "zstd")?;
        return Ok((out, "zstd"));
    }
    Ok((d.to_vec(), "none"))
}

/// qs2 format (qs2::qs_save): 24 byte header, then zstd blocks [u32 size | data] containing an R serialization stream
pub fn qs2_payload(d: &[u8]) -> Res<Vec<u8>> {
    if d.len() < 24 {
        return Err("qs2: file too short".into());
    }
    if d[4] > 1 {
        return Err(format!("qs2: format version {} is newer than supported (1)", d[4]));
    }
    if d[5] != 1 {
        return Err("qs2: unknown compression".into());
    }
    if d[6] != 2 {
        return Err("qs2: big-endian file".into());
    }
    let mut p = 24usize;
    let mut out = Vec::new();
    while p + 4 <= d.len() {
        let zs = u32::from_le_bytes([d[p], d[p + 1], d[p + 2], d[p + 3]]);
        p += 4;
        let shuffled = zs & 0x8000_0000 != 0;
        let n = (zs & 0x7fff_ffff) as usize;
        if p + n > d.len() {
            return Err("qs2: truncated block".into());
        }
        let block = zstd_block(&d[p..p + n], out.len())?;
        p += n;
        if shuffled {
            out.extend_from_slice(&unshuffle(&block, 8));
        } else {
            out.extend_from_slice(&block);
        }
    }
    Ok(out)
}

/// one zstd block of a qs2 / qdata file; `before`: bytes of the earlier blocks (they count against the total limit)
pub(crate) fn zstd_block(z: &[u8], before: usize) -> Res<Vec<u8>> {
    use std::io::Read;
    let limit = max_decompressed();
    let room = limit.saturating_sub(before as u64);
    let dec = ruzstd::decoding::StreamingDecoder::new(z).map_err(|e| format!("qs2 zstd: {e}"))?;
    let mut out = Vec::new();
    let n = dec.take(room.saturating_add(1)).read_to_end(&mut out).map_err(|e| format!("qs2 zstd: {e}"))?;
    if n as u64 > room {
        return Err(format!("qs2 zstd: decompressed data larger than the limit of {} MiB (corrupt file or decompression bomb)", limit >> 20));
    }
    Ok(out)
}

/// inverse of the blosc-style byte shuffle with element size `es` (trailing remainder bytes unchanged)
pub fn unshuffle(s: &[u8], es: usize) -> Vec<u8> {
    let n = s.len();
    let rem = n % es;
    let ne = (n - rem) / es;
    let mut out = vec![0u8; n];
    for j in 0..es {
        for i in 0..ne {
            out[i * es + j] = s[j * ne + i];
        }
    }
    out[n - rem..].copy_from_slice(&s[n - rem..]);
    out
}

/// Read any supported file (bytes) into an R object.
pub fn load_bytes(d: &[u8]) -> Res<Loaded> {
    if d.len() >= 4 && d[0..3] == [0x0B, 0x0E, 0x0A] {
        match d[3] {
            0xC1 => {
                let s = qs2_payload(d)?;
                let mut u = Unserializer::new(&s)?;
                let obj = u.read()?;
                let mut hdr = [0u8; 24];
                hdr.copy_from_slice(&d[..24]);
                let reals = std::mem::take(&mut u.reals);
                let layout = std::mem::take(&mut u.layout);
                let xdr = u.xdr;
                let fmt = format!("qs2 v{} (zstd{}), R serialization v{} by R {}", d[4], if d[7] != 0 { ", shuffle" } else { "" }, u.version, u.writer_version);
                drop(u);
                return Ok(Loaded { obj, source: Some(Source { payload: s, xdr, container: Container::Qs2(hdr), reals, layout }), obj_name: None, other_names: vec![], format: fmt });
            }
            0xCD => return crate::qdata::load_qdata(d),
            0x0C => return Err("legacy 'qs' format (qs::qsave) is not supported; re-save with qs2::qs_save or saveRDS".into()),
            _ => {}
        }
    }
    let (raw, comp) = decompress(d)?;
    if raw.starts_with(b"RDX2\n") || raw.starts_with(b"RDX3\n") || raw.starts_with(b"RDB2\n") || raw.starts_with(b"RDB3\n") {
        let mut u = Unserializer::new(&raw[5..])?;
        let top = u.read()?;
        let fmt = format!("RData ({}), R serialization v{} by R {}", comp, u.version, u.writer_version);
        let (names, objs): (Vec<String>, Vec<RObj>) = match &top.val {
            RVal::Pair(_, items) => items.iter().map(|(t, o)| (t.clone().unwrap_or_default(), o.clone())).unzip(),
            _ => return Err("RData: unexpected top-level object".into()),
        };
        // first shape-like object
        let idx = objs
            .iter()
            .position(|x| x.inherits(&["MemRBC", "MemChain", "MemRBC_Ens"]))
            .or_else(|| objs.iter().position(|x| x.is_numeric() || x.is_list()))
            .ok_or("RData: no shape object in the file")?;
        let others = names.iter().enumerate().filter(|(i, _)| *i != idx).map(|(_, n)| n.clone()).collect();
        let reals = u.reals.iter().map(|(k, v)| (*k, v + 5)).collect();
        let xdr = u.xdr;
        let src = Source { payload: raw.clone(), xdr, container: Container::RData(comp), reals, layout: u.layout.shifted(5) };
        return Ok(Loaded { obj: objs[idx].clone(), source: Some(src), obj_name: Some(names[idx].clone()), other_names: others, format: fmt });
    }
    if raw.starts_with(b"RDA") {
        return Err("ASCII RData files are not supported".into());
    }
    let mut u = Unserializer::new(&raw)?;
    let obj = u.read()?;
    let fmt = format!("RDS ({}), R serialization v{} by R {}", comp, u.version, u.writer_version);
    let reals = std::mem::take(&mut u.reals);
    let layout = std::mem::take(&mut u.layout);
    let xdr = u.xdr;
    drop(u);
    Ok(Loaded { obj, source: Some(Source { payload: raw, xdr, container: Container::Rds(comp), reals, layout }), obj_name: None, other_names: vec![], format: fmt })
}

// ------------------------------------------------------------------------------------------------
// writing

/// Write coefficients as an .rds file readable by R (readRDS) and by the viewer: a double matrix [nrow, 3]
/// (column-major) with attributes C0 and comment; XDR, serialization version 2, gzip.
pub fn write_coef_rds(path: &std::path::Path, data: &[f64], nrow: usize, c0: f64, comment: &str) -> std::io::Result<()> {
    use std::io::Write;
    let mut b: Vec<u8> = Vec::new();
    let int = |b: &mut Vec<u8>, v: i32| b.extend_from_slice(&v.to_be_bytes());
    b.extend_from_slice(b"X\n");
    int(&mut b, 2);
    int(&mut b, 0x0004_0601); // written "as" R 4.6.1
    int(&mut b, 0x0002_0300);
    let sym = |b: &mut Vec<u8>, s: &str| {
        int(b, 1); // SYMSXP
        int(b, 9 | (1 << 15)); // CHARSXP, ASCII
        int(b, s.len() as i32);
        b.extend_from_slice(s.as_bytes());
    };
    // REALSXP with attributes
    int(&mut b, 14 | (1 << 9));
    int(&mut b, data.len() as i32);
    for v in data {
        b.extend_from_slice(&v.to_be_bytes());
    }
    // attribute pairlist: dim, C0, comment
    int(&mut b, 2 | (1 << 10));
    sym(&mut b, "dim");
    int(&mut b, 13);
    int(&mut b, 2);
    int(&mut b, nrow as i32);
    int(&mut b, (data.len() / nrow.max(1)) as i32);
    int(&mut b, 2 | (1 << 10));
    sym(&mut b, "C0");
    int(&mut b, 14);
    int(&mut b, 1);
    b.extend_from_slice(&c0.to_be_bytes());
    int(&mut b, 2 | (1 << 10));
    sym(&mut b, "comment");
    int(&mut b, 16);
    int(&mut b, 1);
    int(&mut b, 9 | (1 << 15));
    int(&mut b, comment.len() as i32);
    b.extend_from_slice(comment.as_bytes());
    int(&mut b, 254); // end of pairlist
    let f = std::fs::File::create(path)?;
    let mut z = flate2::write::GzEncoder::new(f, flate2::Compression::default());
    z.write_all(&b)?;
    z.finish()?;
    Ok(())
}
