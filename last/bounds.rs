// For many objectives c solves  max c.v  subject to  C v <= b,  l <= v <= u  (one matrix, hundreds of objectives) and returns the multipliers.
// Mehrotra's interior-point method with a dense normal matrix. No external libraries. The multipliers are verified by check.py in exact arithmetic,
// so an error here can only cost strength of a bound, never its validity.
// rustc --edition 2021 -C opt-level=3 -C target-cpu=native bounds.rs;  ./bounds INPUT OUTPUT THREADS
use std::{env, fs, sync::{atomic::{AtomicUsize, Ordering::Relaxed}, Mutex}, thread, time::Instant};

struct Lp { n: usize, r: usize, k: usize, ptr: Vec<usize>, idx: Vec<u32>, val: Vec<f64>, b: Vec<f64>, l: Vec<f64>, u: Vec<f64>, v0: Vec<f64>, cp: Vec<usize>, ci: Vec<u32>, cv: Vec<f64>, abs_tol: f64, rel_tol: f64 }

struct In<'a> { d: &'a [u8], p: usize }
impl<'a> In<'a> {
    fn u64s(&mut self, k: usize) -> Vec<usize> { let s = &self.d[self.p..self.p + 8 * k]; self.p += 8 * k; s.chunks_exact(8).map(|c| u64::from_le_bytes(c.try_into().unwrap()) as usize).collect() }
    fn f64s(&mut self, k: usize) -> Vec<f64> { let s = &self.d[self.p..self.p + 8 * k]; self.p += 8 * k; s.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect() }
}

fn load(path: &str) -> Lp {
    let d = fs::read(path).expect("input"); let mut q = In { d: &d, p: 0 };
    let h = q.u64s(5); let (n, r, nz, k, cz) = (h[0], h[1], h[2], h[3], h[4]); let t = q.f64s(2);
    let p0 = q.u64s(r + 1); let i0 = q.u64s(nz); let v0 = q.f64s(nz);
    // row indices increasing, repetitions added up: otherwise the normal matrix would count their cross term once instead of twice
    let (mut ptr, mut idx, mut val) = (vec![0usize], Vec::with_capacity(nz), Vec::with_capacity(nz));
    for i in 0..r {
        let mut e: Vec<(usize, f64)> = (p0[i]..p0[i + 1]).map(|j| (i0[j], v0[j])).collect(); e.sort_by_key(|x| x.0);
        let start = idx.len();
        for (j, v) in e { if idx.len() > start && *idx.last().unwrap() == j as u32 { *val.last_mut().unwrap() += v } else { idx.push(j as u32); val.push(v) } }
        ptr.push(idx.len());
    }
    let b = q.f64s(r); let l = q.f64s(n); let u = q.f64s(n); let s = q.f64s(n); let cp = q.u64s(k + 1); let ci = q.u64s(cz).into_iter().map(|x| x as u32).collect(); let cv = q.f64s(cz);
    assert!(q.p == d.len(), "trailing bytes"); assert!(idx.iter().all(|&j| (j as usize) < n));
    Lp { n, r, k, ptr, idx, val, b, l, u, v0: s, cp, ci, cv, abs_tol: t[0], rel_tol: t[1] }
}

#[inline] fn dot(a: &[f64], b: &[f64]) -> f64 {
    let (mut s, mut x, mut y) = ([0f64; 16], a.chunks_exact(16), b[..a.len()].chunks_exact(16));
    for (p, q) in (&mut x).zip(&mut y) { for i in 0..16 { s[i] = p[i].mul_add(q[i], s[i]); } }
    s.iter().sum::<f64>() + x.remainder().iter().zip(y.remainder()).map(|(p, q)| p * q).sum::<f64>()
}

struct Work { h: Vec<f64>, l: Vec<f64> }

impl Lp {
    fn mul(&self, v: &[f64], o: &mut [f64]) {
        for i in 0..self.r { let mut s = 0.0; for j in self.ptr[i]..self.ptr[i + 1] { s += self.val[j] * v[self.idx[j] as usize]; } o[i] = s; }
        for i in 0..self.n { o[self.r + i] = v[i]; o[self.r + self.n + i] = -v[i]; }
    }
    fn tmul(&self, y: &[f64], o: &mut [f64]) {
        for i in 0..self.n { o[i] = y[self.r + i] - y[self.r + self.n + i]; }
        for i in 0..self.r { let w = y[i]; if w != 0.0 { for j in self.ptr[i]..self.ptr[i + 1] { o[self.idx[j] as usize] += w * self.val[j]; } } }
    }
    fn factor(&self, d: &[f64], w: &mut Work) -> bool {
        let n = self.n; w.h.iter_mut().for_each(|x| *x = 0.0);
        for i in 0..self.r {
            let (a, e) = (self.ptr[i], self.ptr[i + 1]); let (ix, vx) = (&self.idx[a..e], &self.val[a..e]);
            for p in 0..ix.len() { let g = d[i] * vx[p]; let row = &mut w.h[ix[p] as usize * n..][..n]; for q in 0..=p { row[ix[q] as usize] += g * vx[q]; } }
        }
        let mut tr = 0.0; for i in 0..n { w.h[i * n + i] += d[self.r + i] + d[self.r + n + i]; tr += w.h[i * n + i]; }
        'again: for reg in [1e-14, 1e-11, 1e-9, 1e-7] {
            let add = reg * tr / n as f64;
            for i in 0..n {
                let (up, lo) = w.l.split_at_mut(i * n); let li = &mut lo[..n];
                for j in 0..i { let lj = &up[j * n..j * n + j + 1]; li[j] = (w.h[i * n + j] - dot(&lj[..j], &li[..j])) * lj[j]; }   // the diagonal holds 1/L_jj
                let p = w.h[i * n + i] + add - dot(&li[..i], &li[..i]); if !(p > 0.0) { continue 'again; } li[i] = 1.0 / p.sqrt();
            }
            return true;
        }
        false
    }
    fn back(&self, w: &Work, x: &mut [f64]) {
        let n = self.n;
        for i in 0..n { let li = &w.l[i * n..i * n + i + 1]; x[i] = (x[i] - dot(&li[..i], &x[..i])) * li[i]; }
        for i in (0..n).rev() { let li = &w.l[i * n..i * n + i + 1]; let t = x[i] * li[i]; x[i] = t; for (a, b) in x[..i].iter_mut().zip(&li[..i]) { *a -= t * b; } }
    }
    /// upper bound for c.v from the row multipliers z; the residual is charged on the box, as in check.py
    fn bound(&self, c: &[f64], z: impl Fn(usize) -> f64, r: &mut [f64]) -> f64 {
        r.copy_from_slice(c); let mut s = 0.0;
        for i in 0..self.r { let w = z(i); if w > 0.0 { s += w * self.b[i]; for j in self.ptr[i]..self.ptr[i + 1] { r[self.idx[j] as usize] -= w * self.val[j]; } } }
        for i in 0..self.n { s += (r[i] * self.l[i]).max(r[i] * self.u[i]); } s
    }
    fn solve(&self, c: &[f64], w: &mut Work) -> Option<(f64, Vec<(u32, f64)>, usize)> {
        let (n, r, m) = (self.n, self.r, self.r + 2 * self.n); let z = || vec![0f64; m];
        let rhsb = |i: usize| if i < r { self.b[i] } else if i < r + n { self.u[i - r] } else { -self.l[i - r - n] };
        let (mut v, mut y, mut s, mut av, mut rp, mut d) = (self.v0.clone(), vec![1.0 / (m as f64).sqrt(); m], z(), z(), z(), z());
        let (mut aty, mut rd, mut q, mut dv, mut tm, mut ds, mut dy, mut corr, mut adv) = (vec![0f64; n], vec![0f64; n], vec![0f64; n], vec![0f64; n], z(), z(), z(), z(), z());
        self.mul(&v, &mut av); for i in 0..m { s[i] = (rhsb(i) - av[i]).max(1e-2); }
        // c.v cannot be lower than this inside the box: once the bound is below, the box is empty and there is nothing more to compute
        let floor: f64 = (0..n).map(|i| (c[i] * self.l[i]).min(c[i] * self.u[i])).sum(); let deep = floor - 0.05 * floor.abs().max(1.0);
        let mut it = 0;
        while it < 90 {
            it += 1; self.mul(&v, &mut av); self.tmul(&y, &mut aty); let (mut e1, mut e2, mut mu) = (0f64, 0f64, 0f64);
            for i in 0..m { rp[i] = rhsb(i) - av[i] - s[i]; e1 = e1.max(rp[i].abs()); mu += y[i] * s[i]; d[i] = y[i] / s[i]; } for i in 0..n { rd[i] = c[i] - aty[i]; e2 = e2.max(rd[i].abs()); }
            let cv: f64 = c.iter().zip(&v).map(|(a, b)| a * b).sum(); if !mu.is_finite() { return None; } if e1 < 1e-8 && e2 < 1e-9 && mu < 1e-9 * (1.0 + cv.abs()) { break; } mu /= m as f64;
            // any y >= 0 already gives a valid bound: stop as soon as it hardly differs from an attained value
            if it > 7 { let b = self.bound(c, |i| if y[i] > 1e-10 { y[i] } else { 0.0 }, &mut q); if b < deep || (e1 < 1e-6 && b - cv < 0.2 * (self.abs_tol + self.rel_tol * b.abs().max(1.0))) { break; } }
            if !self.factor(&d, w) { if it > 15 { break } else { return None } }
            corr.iter_mut().for_each(|x| *x = 0.0); let mut sig = 0.0; let (mut ap, mut ad) = (1f64, 1f64);
            for pass in 0..2 {
                for i in 0..m { let rc = sig * mu - y[i] * s[i] - corr[i]; ds[i] = rc; tm[i] = (rc - y[i] * rp[i]) / s[i]; }          // ds holds rc for now
                self.tmul(&tm, &mut q); for i in 0..n { dv[i] = rd[i] - q[i]; } self.back(w, &mut dv); self.mul(&dv, &mut adv);
                ap = 1.0; ad = 1.0; for i in 0..m { let rc = ds[i]; ds[i] = rp[i] - adv[i]; dy[i] = (rc - y[i] * ds[i]) / s[i]; if ds[i] < 0.0 { ap = ap.min(-0.9995 * s[i] / ds[i]); } if dy[i] < 0.0 { ad = ad.min(-0.9995 * y[i] / dy[i]); } }
                if pass == 0 { let a: f64 = (0..m).map(|i| (s[i] + ap * ds[i]) * (y[i] + ad * dy[i])).sum::<f64>() / m as f64; sig = (a / mu).powi(3); for i in 0..m { corr[i] = ds[i] * dy[i]; } }
            }
            for i in 0..n { v[i] += ap * dv[i]; } for i in 0..m { s[i] += ap * ds[i]; y[i] += ad * dy[i]; }
        }
        let b0 = self.bound(c, |i| if y[i] > 1e-10 { y[i] } else { 0.0 }, &mut q); if !b0.is_finite() { return None; }
        let top = y[..r].iter().fold(1f64, |a, &b| a.max(b)); let allow = self.abs_tol + self.rel_tol * b0.abs().max(1.0); let mut best = (b0, 1e-10);
        for t in [3e-4, 1e-4, 3e-5, 1e-5, 3e-6, 1e-6, 1e-7, 1e-8, 1e-10] { let g = t * top; let b = self.bound(c, |i| if y[i] > g { y[i] } else { 0.0 }, &mut q); if b <= b0 + allow { best = (b, g); break; } }
        Some((best.0, (0..r).filter(|&i| y[i] > best.1).map(|i| (i as u32, y[i])).collect(), it))
    }
}

fn main() {
    let a: Vec<String> = env::args().collect(); let lp = load(&a[1]); let jobs: usize = a[3].parse().unwrap(); let t0 = Instant::now();
    let (next, out, its) = (AtomicUsize::new(0), Mutex::new(vec![None; lp.k]), AtomicUsize::new(0));
    thread::scope(|sc| { for _ in 0..jobs.min(lp.k.max(1)) { sc.spawn(|| {
        let mut w = Work { h: vec![0.0; lp.n * lp.n], l: vec![0.0; lp.n * lp.n] }; let mut c = vec![0f64; lp.n];
        loop { let k = next.fetch_add(1, Relaxed); if k >= lp.k { break; } c.iter_mut().for_each(|x| *x = 0.0); for j in lp.cp[k]..lp.cp[k + 1] { c[lp.ci[j] as usize] = lp.cv[j]; }
            let g = lp.solve(&c, &mut w); if let Some(x) = &g { its.fetch_add(x.2, Relaxed); } out.lock().unwrap()[k] = Some(g); }
    }); } });
    let (mut o, mut bad) = (Vec::new(), 0);
    for g in out.into_inner().unwrap() { match g.unwrap() {
        Some((b, z, _)) => { o.extend((z.len() as u64).to_le_bytes()); o.extend(b.to_le_bytes()); for (i, _) in &z { o.extend((*i as u64).to_le_bytes()); } for (_, y) in &z { o.extend(y.to_le_bytes()); } }
        None => { bad += 1; o.extend(u64::MAX.to_le_bytes()); o.extend(f64::NAN.to_le_bytes()); } } }
    fs::write(&a[2], o).unwrap(); println!("rows {} columns {} objectives {} unanswered {} steps {} in {:.1} s", lp.r, lp.n, lp.k, bad, its.load(Relaxed), t0.elapsed().as_secs_f64());
}
