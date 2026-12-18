//! Minimal writer of R serialization streams (XDR, version 3) for objects built in the viewer: numeric,
//! integer, logical and character vectors, lists, NULL, with attributes (names, dim, dimnames, class, ...).
//! Used to write a MemRBC 0.7.0 object read as a chain as a new MemChain object.

use std::collections::HashMap;

/// an R value with attributes
#[derive(Clone, Debug)]
pub struct W {
    pub v: V,
    pub attr: Vec<(String, W)>,
}

#[derive(Clone, Debug)]
pub enum V {
    Null,
    Real(Vec<f64>),
    Int(Vec<i32>),
    Lgl(Vec<i32>),
    Str(Vec<Option<String>>),
    List(Vec<W>),
    /// a raw vector (bytes), e.g. a PNG image
    Raw(Vec<u8>),
}

pub const NA_INT: i32 = i32::MIN;

/// R's NA_real_
pub fn na_real() -> f64 {
    f64::from_bits(0x7FF0_0000_0000_07A2)
}

impl W {
    pub fn new(v: V) -> W {
        W { v, attr: Vec::new() }
    }
    pub fn null() -> W {
        W::new(V::Null)
    }
    pub fn real(x: Vec<f64>) -> W {
        W::new(V::Real(x))
    }
    pub fn real1(x: f64) -> W {
        W::new(V::Real(vec![x]))
    }
    pub fn int(x: Vec<i32>) -> W {
        W::new(V::Int(x))
    }
    pub fn int1(x: i32) -> W {
        W::new(V::Int(vec![x]))
    }
    pub fn lgl1(x: Option<bool>) -> W {
        W::new(V::Lgl(vec![x.map_or(NA_INT, |b| b as i32)]))
    }
    pub fn str1(s: &str) -> W {
        W::new(V::Str(vec![Some(s.to_string())]))
    }
    pub fn strs(s: &[&str]) -> W {
        W::new(V::Str(s.iter().map(|x| Some(x.to_string())).collect()))
    }
    /// list with names
    pub fn named(items: Vec<(&str, W)>) -> W {
        let names: Vec<&str> = items.iter().map(|x| x.0).collect();
        W { v: V::List(items.into_iter().map(|x| x.1).collect()), attr: vec![("names".into(), W::strs(&names))] }
    }
    /// a named list with one more element `name` (appended to the values and the names)
    pub fn with_elem(mut self, name: &str, x: W) -> W {
        if let V::List(v) = &mut self.v {
            v.push(x);
            for (k, a) in self.attr.iter_mut() {
                if k == "names" {
                    if let V::Str(n) = &mut a.v {
                        n.push(Some(name.to_string()));
                    }
                }
            }
        }
        self
    }
    pub fn list(items: Vec<W>) -> W {
        W::new(V::List(items))
    }
    pub fn with(mut self, name: &str, a: W) -> W {
        self.attr.push((name.to_string(), a));
        self
    }
    /// matrix dimensions
    pub fn dim(self, nr: usize, nc: usize) -> W {
        self.with("dim", W::int(vec![nr as i32, nc as i32]))
    }
    pub fn class(self, cls: &[&str]) -> W {
        self.with("class", W::strs(cls))
    }
}

struct Writer {
    b: Vec<u8>,
    syms: HashMap<String, usize>,
    nref: usize,
    /// little-endian (native binary format) instead of XDR
    le: bool,
    /// only the symbols in `syms` may be used (an item inserted into an existing stream must not define new
    /// reference-table entries); `fail` is set otherwise
    frozen: bool,
    fail: bool,
}

impl Writer {
    fn int(&mut self, v: i32) {
        if self.le {
            self.b.extend_from_slice(&v.to_le_bytes());
        } else {
            self.b.extend_from_slice(&v.to_be_bytes());
        }
    }
    fn dbl(&mut self, v: f64) {
        if self.le {
            self.b.extend_from_slice(&v.to_le_bytes());
        } else {
            self.b.extend_from_slice(&v.to_be_bytes());
        }
    }
    fn charsxp(&mut self, s: Option<&str>) {
        match s {
            None => {
                self.int(9);
                self.int(-1);
            }
            Some(s) => {
                // gp levels: ASCII 64, UTF8 8 (shifted by 12)
                self.int(9 | if s.is_ascii() { 1 << 18 } else { 1 << 15 });
                self.int(s.len() as i32);
                self.b.extend_from_slice(s.as_bytes());
            }
        }
    }
    fn sym(&mut self, name: &str) {
        if let Some(&i) = self.syms.get(name) {
            if i < (1 << 23) {
                self.int(((i << 8) | 255) as i32);
            } else {
                self.int(255);
                self.int(i as i32);
            }
            return;
        }
        if self.frozen {
            self.fail = true;
            return;
        }
        self.int(1);
        self.charsxp(Some(name));
        self.nref += 1;
        self.syms.insert(name.to_string(), self.nref);
    }
    fn item(&mut self, w: &W) {
        let ty = match &w.v {
            V::Null => {
                self.int(254);
                return;
            }
            V::Real(_) => 14,
            V::Int(_) => 13,
            V::Lgl(_) => 10,
            V::Str(_) => 16,
            V::List(_) => 19,
            V::Raw(_) => 24,
        };
        let is_obj = w.attr.iter().any(|a| a.0 == "class");
        self.int(ty | if is_obj { 1 << 8 } else { 0 } | if w.attr.is_empty() { 0 } else { 1 << 9 });
        match &w.v {
            V::Real(x) => {
                self.int(x.len() as i32);
                for &v in x {
                    self.dbl(v);
                }
            }
            V::Int(x) | V::Lgl(x) => {
                self.int(x.len() as i32);
                for &v in x {
                    self.int(v);
                }
            }
            V::Str(x) => {
                self.int(x.len() as i32);
                for s in x {
                    self.charsxp(s.as_deref());
                }
            }
            V::List(x) => {
                self.int(x.len() as i32);
                for e in x {
                    self.item(e);
                }
            }
            V::Raw(x) => {
                self.int(x.len() as i32);
                self.b.extend_from_slice(x);
            }
            V::Null => {}
        }
        if !w.attr.is_empty() {
            for (name, a) in &w.attr {
                self.int(2 | (1 << 10));
                self.sym(name);
                self.item(a);
            }
            self.int(254);
        }
    }
}

/// serialization stream (XDR, version 3, "UTF-8") of `w`
pub fn serialize(w: &W) -> Vec<u8> {
    let mut wr = Writer { b: Vec::new(), syms: HashMap::new(), nref: 0, le: false, frozen: false, fail: false };
    wr.b.extend_from_slice(b"X\n");
    wr.int(3);
    wr.int(0x0004_0601); // written "as" R 4.6.1
    wr.int(0x0003_0500);
    wr.int(5);
    wr.b.extend_from_slice(b"UTF-8");
    wr.item(w);
    wr.b
}

/// `w` as one item to insert into an existing serialization stream (XDR if `xdr`, else native little-endian),
/// with the symbols it uses taken as references to their earlier definitions in that stream (`known`: symbol name
/// -> reference index). None if `w` needs a symbol that is not in `known`.
pub fn item_bytes(w: &W, xdr: bool, known: &HashMap<String, usize>) -> Option<Vec<u8>> {
    let mut wr = Writer { b: Vec::new(), syms: known.clone(), nref: 0, le: !xdr, frozen: true, fail: false };
    wr.item(w);
    (!wr.fail).then_some(wr.b)
}

