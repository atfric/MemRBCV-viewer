//! qdata format (qs2::qd_save): same 24 byte header and zstd block framing as qs2, but its own compact
//! object encoding instead of R serialization. Current qdata-cpp writes the object structure first and the
//! vector payloads afterwards (strings, complex, real, integer/logical, raw); older versions wrote the
//! payloads inline. All layouts are tried.

use crate::rser::{Loaded, RNode, RObj, RVal};
use std::rc::Rc;

#[derive(Clone, Copy, PartialEq)]
enum Mode {
    Deferred,
    InlineDataFirst,
    InlineAttrFirst,
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum T {
    Nil,
    Lgl,
    Int,
    Real,
    Cplx,
    Chr,
    List,
    Raw,
    Attr,
}

enum Pending {
    Str(usize),
    Cplx(usize),
    Real(usize),
    Int(usize),
    Raw(usize),
}

struct Q<'a> {
    d: &'a [u8],
    p: usize,
    mode: Mode,
    // deferred payload slots: (slot id, length)
    slots: Vec<(Pending, usize)>,
    filled: Vec<Option<RVal>>,
    depth: usize,
}

type Res<T> = Result<T, String>;

impl<'a> Q<'a> {
    fn take(&mut self, n: usize) -> Res<&'a [u8]> {
        if self.p + n > self.d.len() {
            return Err("qdata: unexpected end".into());
        }
        let s = &self.d[self.p..self.p + n];
        self.p += n;
        Ok(s)
    }
    fn u8(&mut self) -> Res<u8> {
        Ok(self.take(1)?[0])
    }
    fn u16(&mut self) -> Res<u64> {
        let b = self.take(2)?;
        Ok(u16::from_le_bytes([b[0], b[1]]) as u64)
    }
    fn u32(&mut self) -> Res<u64> {
        let b = self.take(4)?;
        Ok(u32::from_le_bytes([b[0], b[1], b[2], b[3]]) as u64)
    }
    fn u64(&mut self) -> Res<u64> {
        let b = self.take(8)?;
        let mut a = [0u8; 8];
        a.copy_from_slice(b);
        Ok(u64::from_le_bytes(a))
    }

    fn decode(&mut self, h: u8) -> Res<(T, u64)> {
        let h5 = h & 0xE0;
        if h5 == 0 {
            Ok(match h {
                0x00 => (T::Nil, 0),
                0x0D => (T::Lgl, self.u8()? as u64),
                0x0E => (T::Lgl, self.u16()?),
                0x0F => (T::Lgl, self.u32()?),
                0x10 => (T::Lgl, self.u64()?),
                0x09 => (T::Int, self.u8()? as u64),
                0x0A => (T::Int, self.u16()?),
                0x0B => (T::Int, self.u32()?),
                0x0C => (T::Int, self.u64()?),
                0x05 => (T::Real, self.u8()? as u64),
                0x06 => (T::Real, self.u16()?),
                0x07 => (T::Real, self.u32()?),
                0x08 => (T::Real, self.u64()?),
                0x15 => (T::Cplx, self.u32()?),
                0x16 => (T::Cplx, self.u64()?),
                0x11 => (T::Chr, self.u8()? as u64),
                0x12 => (T::Chr, self.u16()?),
                0x13 => (T::Chr, self.u32()?),
                0x14 => (T::Chr, self.u64()?),
                0x01 => (T::List, self.u8()? as u64),
                0x02 => (T::List, self.u16()?),
                0x03 => (T::List, self.u32()?),
                0x04 => (T::List, self.u64()?),
                0x17 => (T::Raw, self.u32()?),
                0x18 => (T::Raw, self.u64()?),
                0x1E => (T::Attr, self.u8()? as u64),
                0x1F => (T::Attr, self.u32()?),
                _ => return Err(format!("qdata: unknown header byte {h:#x}")),
            })
        } else {
            let len = (h & 0x1F) as u64;
            Ok(match h5 {
                0x80 => (T::Lgl, len),
                0x60 => (T::Int, len),
                0x40 => (T::Real, len),
                0xA0 => (T::Chr, len),
                0x20 => (T::List, len),
                0xE0 => (T::Attr, len),
                _ => return Err(format!("qdata: unknown header byte {h:#x}")),
            })
        }
    }

    fn header(&mut self) -> Res<(T, usize, usize)> {
        let h = self.u8()?;
        let (mut t, mut len) = self.decode(h)?;
        let mut na = 0;
        if t == T::Attr {
            na = len as usize;
            let h2 = self.u8()?;
            let (t2, l2) = self.decode(h2)?;
            if t2 == T::Attr || t2 == T::Nil {
                return Err("qdata: malformed header".into());
            }
            t = t2;
            len = l2;
        }
        if len as usize > self.d.len() * 8 + 64 {
            return Err("qdata: implausible length".into());
        }
        Ok((t, len as usize, na))
    }

    fn string(&mut self) -> Res<Option<String>> {
        let f = self.u8()?;
        let n = match f {
            253 => self.u16()? as usize,
            254 => self.u32()? as usize,
            255 => return Ok(None),
            x => x as usize,
        };
        Ok(Some(String::from_utf8_lossy(self.take(n)?).into_owned()))
    }

    fn attrs(&mut self, na: usize) -> Res<Vec<(String, RObj)>> {
        let mut v = Vec::with_capacity(na.min(1024));
        for _ in 0..na {
            let name = self.string()?.ok_or("qdata: NA attribute name")?;
            let o = self.object()?;
            v.push((name, o));
        }
        Ok(v)
    }

    fn payload(&mut self, t: T, n: usize) -> Res<RVal> {
        Ok(match t {
            T::Lgl | T::Int => {
                let b = self.take(4 * n)?;
                let v: Vec<i32> = b.chunks(4).map(|c| i32::from_le_bytes([c[0], c[1], c[2], c[3]])).collect();
                if t == T::Lgl { RVal::Lgl(v) } else { RVal::Int(v) }
            }
            T::Real => {
                let b = self.take(8 * n)?;
                RVal::Real(b.chunks(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect())
            }
            T::Cplx => {
                let b = self.take(16 * n)?;
                RVal::Cplx(b.chunks(16).map(|c| (f64::from_le_bytes(c[0..8].try_into().unwrap()), f64::from_le_bytes(c[8..16].try_into().unwrap()))).collect())
            }
            T::Raw => RVal::Raw(self.take(n)?.to_vec()),
            T::Chr => {
                let mut v = Vec::with_capacity(n.min(1 << 20));
                for _ in 0..n {
                    v.push(self.string()?);
                }
                RVal::Str(v)
            }
            _ => RVal::Null,
        })
    }

    fn object(&mut self) -> Res<RObj> {
        self.depth += 1;
        if self.depth > 400 {
            return Err("qdata: nesting too deep".into());
        }
        let (t, n, na) = self.header()?;
        let r = match t {
            T::Nil => RNode::new(RVal::Null),
            T::List => {
                let attr = self.attrs(na)?;
                let mut el = Vec::with_capacity(n.min(1 << 20));
                for _ in 0..n {
                    el.push(self.object()?);
                }
                Rc::new(RNode { val: RVal::List(el), attr })
            }
            _ => match self.mode {
                Mode::Deferred => {
                    let attr = self.attrs(na)?;
                    let val = if n == 0 {
                        self.payload(t, 0)?
                    } else {
                        let id = self.filled.len();
                        self.filled.push(None);
                        let kind = match t {
                            T::Chr => Pending::Str(id),
                            T::Cplx => Pending::Cplx(id),
                            T::Real => Pending::Real(id),
                            T::Raw => Pending::Raw(id),
                            _ => Pending::Int(id),
                        };
                        self.slots.push((kind, n));
                        // placeholder carrying the type for later fill
                        RVal::Other(match t { T::Lgl => "lgl", T::Int => "int", T::Real => "real", T::Cplx => "cplx", T::Chr => "chr", _ => "raw" })
                    };
                    let mut node = RNode { val, attr };
                    if let RVal::Other(_) = node.val {
                        node.attr.push(("\u{0}slot".into(), RNode::new(RVal::Int(vec![(self.filled.len() - 1) as i32]))));
                    }
                    Rc::new(node)
                }
                Mode::InlineDataFirst => {
                    let val = self.payload(t, n)?;
                    let attr = self.attrs(na)?;
                    Rc::new(RNode { val, attr })
                }
                Mode::InlineAttrFirst => {
                    let attr = self.attrs(na)?;
                    let val = self.payload(t, n)?;
                    Rc::new(RNode { val, attr })
                }
            },
        };
        self.depth -= 1;
        Ok(r)
    }

    fn read_deferred(&mut self) -> Res<()> {
        let slots = std::mem::take(&mut self.slots);
        for order in 0..5 {
            for (k, n) in &slots {
                let (id, t) = match (k, order) {
                    (Pending::Str(i), 0) => (*i, T::Chr),
                    (Pending::Cplx(i), 1) => (*i, T::Cplx),
                    (Pending::Real(i), 2) => (*i, T::Real),
                    (Pending::Int(i), 3) => (*i, T::Int),
                    (Pending::Raw(i), 4) => (*i, T::Raw),
                    _ => continue,
                };
                let v = self.payload(t, *n)?;
                self.filled[id] = Some(v);
            }
        }
        Ok(())
    }
}

fn fill(o: &RObj, filled: &mut Vec<Option<RVal>>) -> RObj {
    let attr: Vec<(String, RObj)> = o.attr.iter().filter(|(n, _)| n != "\u{0}slot").map(|(n, v)| (n.clone(), fill(v, filled))).collect();
    let val = match &o.val {
        RVal::List(el) => RVal::List(el.iter().map(|e| fill(e, filled)).collect()),
        RVal::Other(tag) => {
            let id = o.attr("\u{0}slot").and_then(|s| s.num1()).map(|x| x as usize);
            match id.and_then(|i| filled.get_mut(i)).and_then(|s| s.take()) {
                Some(RVal::Int(v)) if *tag == "lgl" => RVal::Lgl(v),
                Some(v) => v,
                None => o.val.clone(),
            }
        }
        v => v.clone(),
    };
    Rc::new(RNode { val, attr })
}

pub fn load_qdata(d: &[u8]) -> Res<Loaded> {
    if d.len() < 24 || d[4] > 1 || d[5] != 1 || d[6] != 2 {
        return Err("qdata: unsupported header (version, compression or endianness)".into());
    }
    // block framing identical to qs2
    let mut fake = d.to_vec();
    fake[3] = 0xC1;
    let s = crate::rser::qs2_payload(&fake)?;
    let mut last = String::new();
    for mode in [Mode::Deferred, Mode::InlineDataFirst, Mode::InlineAttrFirst] {
        let mut q = Q { d: &s, p: 0, mode, slots: Vec::new(), filled: Vec::new(), depth: 0 };
        let r = q.object().and_then(|o| {
            if mode == Mode::Deferred {
                q.read_deferred()?;
            }
            Ok(o)
        });
        match r {
            Ok(o) if q.p == s.len() => {
                let o = if mode == Mode::Deferred { fill(&o, &mut q.filled) } else { o };
                let name = match mode { Mode::Deferred => "deferred", Mode::InlineDataFirst => "inline", Mode::InlineAttrFirst => "inline/attr-first" };
                return Ok(Loaded { obj: o, source: None, obj_name: None, other_names: vec![], format: format!("qdata v{} (zstd{}, {} layout)", d[4], if d[7] != 0 { ", shuffle" } else { "" }, name) });
            }
            Ok(_) => last = format!("qdata: {} trailing bytes", s.len() - q.p),
            Err(e) => last = e,
        }
    }
    Err(last)
}
