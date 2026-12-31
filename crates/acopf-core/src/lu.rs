use klu_sys::*;
use std::cell::RefCell;

pub(crate) struct Lu {
    common: RefCell<KluCommon>,
    sym: *mut KluSymbolic,
    num: *mut KluNumeric,
    cols: Vec<i32>,
    rows: Vec<i32>,
    values: Vec<f64>,
    slots: Vec<usize>,
}
impl Lu {
    pub fn new(n: usize, a: &[(usize, usize, f64)]) -> Result<Self, String> {
        if n == 0
            || n >= i32::MAX as usize
            || a.len() >= i32::MAX as usize
            || a.iter()
                .any(|&(i, j, x)| i >= n || j >= n || !x.is_finite())
        {
            return Err("invalid sparse matrix".into());
        }
        let mut order: Vec<_> = (0..a.len()).collect();
        order.sort_unstable_by_key(|&k| (a[k].1, a[k].0));
        let mut cols = vec![0; n + 1];
        let mut rows = Vec::new();
        let mut values = Vec::new();
        let mut slots = vec![0; a.len()];
        let mut prev = None;
        for k in order {
            let (i, j, v) = a[k];
            if prev != Some((i, j)) {
                cols[j + 1] += 1;
                rows.push(i as i32);
                values.push(0.);
                prev = Some((i, j));
            }
            slots[k] = rows.len() - 1;
            values[slots[k]] += v;
        }
        for j in 0..n {
            cols[j + 1] += cols[j]
        }
        // KLU owns both opaque handles. CSC arrays have checked i32 indices,
        // sorted unique rows and remain live through all numerical operations.
        unsafe {
            let mut c: KluCommon = std::mem::zeroed();
            klu_defaults(&mut c);
            c.tol = 1.;
            let sym = klu_analyze(n as i32, cols.as_ptr(), rows.as_ptr(), &mut c);
            if sym.is_null() {
                return Err("KLU symbolic analysis failed".into());
            }
            let num = klu_factor(
                cols.as_ptr(),
                rows.as_ptr(),
                values.as_mut_ptr(),
                sym,
                &mut c,
            );
            let lu = Self {
                common: RefCell::new(c),
                sym,
                num,
                cols,
                rows,
                values,
                slots,
            };
            if num.is_null() {
                return Err("singular matrix".into());
            }
            Ok(lu)
        }
    }
    pub fn refactor(&mut self, a: &[(usize, usize, f64)]) -> Result<(), String> {
        self.update(a, false)
    }
    pub fn update(&mut self, a: &[(usize, usize, f64)], repivot: bool) -> Result<(), String> {
        if a.len() != self.slots.len() {
            return Err("matrix pattern changed".into());
        }
        self.values.fill(0.);
        for (&(i, j, x), &k) in a.iter().zip(&self.slots) {
            if !x.is_finite()
                || self.rows[k] as usize != i
                || !(self.cols[j]..self.cols[j + 1]).contains(&(k as i32))
            {
                return Err("invalid matrix update".into());
            }
            self.values[k] += x;
        }
        unsafe {
            let c = self.common.get_mut();
            if repivot
                || self.num.is_null()
                || klu_refactor(
                    self.cols.as_ptr(),
                    self.rows.as_ptr(),
                    self.values.as_mut_ptr(),
                    self.sym,
                    self.num,
                    c,
                ) == 0
            {
                klu_free_numeric(&mut self.num, c);
                self.num = klu_factor(
                    self.cols.as_ptr(),
                    self.rows.as_ptr(),
                    self.values.as_mut_ptr(),
                    self.sym,
                    c,
                );
                if self.num.is_null() {
                    return Err("singular refactorization".into());
                }
            }
        }
        Ok(())
    }
    pub fn solve(&self, rhs: &mut [f64]) -> Result<(), String> {
        if rhs.len() + 1 != self.cols.len() || self.num.is_null() {
            return Err("invalid solve dimensions or factor".into());
        }
        let ok = unsafe {
            klu_solve(
                self.sym,
                self.num,
                rhs.len() as i32,
                1,
                rhs.as_mut_ptr(),
                &mut *self.common.borrow_mut(),
            )
        };
        if ok == 0 || rhs.iter().any(|x| !x.is_finite()) {
            return Err("KLU solve failed".into());
        }
        Ok(())
    }
}
impl Drop for Lu {
    fn drop(&mut self) {
        unsafe {
            if !self.num.is_null() {
                klu_free_numeric(&mut self.num, self.common.get_mut());
            }
            klu_free_symbolic(&mut self.sym, self.common.get_mut());
        }
    }
}
