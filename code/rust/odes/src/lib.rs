//! odes -- thin, safe wrappers of the pure-Rust SUNDIALS 7.8.0 port for PROJECT axion_composite.
//!
//! RULE: every time integration of the project uses CVODE with the BDF method (stiff, variable order 1..5,
//! Newton iteration with a dense direct linear solver) or IDA (implicit differential-algebraic BDF). The
//! classical explicit Runge-Kutta method of order 4 is never used.
//!
//! The SUNDIALS port is taken unmodified from its public repository, pinned to one commit (see Cargo.toml);
//! its files are not copied into this repository.
#![allow(non_snake_case)]

use std::any::Any;

/// The right-hand side y' = f(t, y) as a plain function pointer; `p` is the parameter vector.
pub type Rhs = fn(t: f64, y: &[f64], ydot: &mut [f64], p: &[f64]);
/// The residual F(t, y, y') = 0 of a differential-algebraic system; `p` is the parameter vector.
pub type Res = fn(t: f64, y: &[f64], yp: &[f64], r: &mut [f64], p: &[f64]);

struct CvUser {
    f: Rhs,
    p: Vec<f64>,
}
struct IdaUser {
    f: Res,
    p: Vec<f64>,
}

/// Statistics of one integration
#[derive(Clone, Debug, Default)]
pub struct Stats {
    pub nsteps: i64,
    pub nfevals: i64,
}

pub mod cv {
    use super::*;
    use cvode_rs::prelude::*;

    fn rhs_tramp(t: sunrealtype, y: &N_Vector, ydot: &N_Vector, ud: &mut Option<Box<dyn Any>>) -> i32 {
        let u = match ud.as_ref().and_then(|b| b.downcast_ref::<CvUser>()) {
            Some(u) => u,
            None => return -1,
        };
        let yv = N_VGetArrayPointer(y).expect("y").to_vec();
        let mut out = vec![0.0; yv.len()];
        (u.f)(t, &yv, &mut out, &u.p);
        let mut yd = N_VGetArrayPointer(ydot).expect("ydot");
        for i in 0..out.len() {
            yd[i] = out[i];
        }
        if out.iter().all(|x| x.is_finite()) { 0 } else { 1 }
    }

    /// Integrate y' = f(t, y, p) from t0 with CVODE (BDF, dense Newton); returns y at every output time.
    pub fn solve(f: Rhs, p: &[f64], y0: &[f64], t0: f64, touts: &[f64], rtol: f64, atol: f64, maxsteps: i64)
        -> Result<(Vec<Vec<f64>>, Stats), String> {
        let n = y0.len() as sunindextype;
        let mut sunctx: Option<SUNContext> = None;
        if SUNContext_Create(SUN_COMM_NULL, &mut sunctx) != 0 {
            return Err("SUNContext_Create".into());
        }
        let ctx = sunctx.clone().ok_or("ctx")?;
        let y = N_VNew_Serial(n, &ctx).ok_or("N_VNew_Serial")?;
        {
            let mut yv = N_VGetArrayPointer(&y).expect("y");
            for i in 0..y0.len() {
                yv[i] = y0[i];
            }
        }
        let cv = CVodeCreate(CV_BDF, &ctx).ok_or("CVodeCreate")?;
        let r = CVodeInit(&cv, rhs_tramp, t0, &y);
        if r != 0 {
            return Err(format!("CVodeInit {}", r));
        }
        let r = CVodeSStolerances(&cv, rtol, atol);
        if r != 0 {
            return Err(format!("CVodeSStolerances {}", r));
        }
        let r = CVodeSetUserData(&cv, Some(Box::new(CvUser { f, p: p.to_vec() })));
        if r != 0 {
            return Err(format!("CVodeSetUserData {}", r));
        }
        let _ = CVodeSetMaxNumSteps(&cv, maxsteps);
        let A = SUNDenseMatrix(n, n, &ctx).ok_or("SUNDenseMatrix")?;
        let LS = SUNLinSol_Dense(&y, &A, &ctx).ok_or("SUNLinSol_Dense")?;
        let r = CVodeSetLinearSolver(&cv, &LS, Some(&A));
        if r != 0 {
            return Err(format!("CVodeSetLinearSolver {}", r));
        }
        let mut out = Vec::new();
        let mut t: sunrealtype = t0;
        for &tout in touts {
            let r = CVode(&cv, tout, &y, &mut t, CV_NORMAL);
            if r < 0 {
                return Err(format!("CVode returned {} at t = {}", r, t));
            }
            out.push(N_VGetArrayPointer(&y).expect("y").to_vec());
        }
        let mut st = Stats::default();
        let _ = CVodeGetNumSteps(&cv, &mut st.nsteps);
        let _ = CVodeGetNumRhsEvals(&cv, &mut st.nfevals);
        Ok((out, st))
    }
}

pub mod ida {
    use super::*;
    use ida_rs::prelude::*;

    fn res_tramp(t: sunrealtype, yy: &N_Vector, yp: &N_Vector, rr: &N_Vector, ud: &mut Option<Box<dyn Any>>) -> i32 {
        let u = match ud.as_ref().and_then(|b| b.downcast_ref::<IdaUser>()) {
            Some(u) => u,
            None => return -1,
        };
        let yv = N_VGetArrayPointer(yy).expect("yy").to_vec();
        let ypv = N_VGetArrayPointer(yp).expect("yp").to_vec();
        let mut out = vec![0.0; yv.len()];
        (u.f)(t, &yv, &ypv, &mut out, &u.p);
        let mut rv = N_VGetArrayPointer(rr).expect("rr");
        for i in 0..out.len() {
            rv[i] = out[i];
        }
        if out.iter().all(|x| x.is_finite()) { 0 } else { 1 }
    }

    /// Integrate F(t, y, y', p) = 0 with IDA (BDF, dense Newton). `y0`, `yp0` must be consistent initial values
    /// (or `differential` marks the differential components and IDACalcIC corrects the algebraic ones and y'
    /// of the differential ones when `calc_ic` is true).  Returns (y, y') at every output time.
    pub fn solve(f: Res, p: &[f64], y0: &[f64], yp0: &[f64], differential: &[bool], calc_ic: bool, t0: f64,
                 touts: &[f64], rtol: f64, atol: f64, maxsteps: i64) -> Result<(Vec<(Vec<f64>, Vec<f64>)>, Stats), String> {
        let n = y0.len() as sunindextype;
        let mut sunctx: Option<SUNContext> = None;
        if SUNContext_Create(SUN_COMM_NULL, &mut sunctx) != 0 {
            return Err("SUNContext_Create".into());
        }
        let ctx = sunctx.clone().ok_or("ctx")?;
        let yy = N_VNew_Serial(n, &ctx).ok_or("N_VNew_Serial")?;
        let yp = N_VClone(&yy).ok_or("N_VClone")?;
        let id = N_VClone(&yy).ok_or("N_VClone")?;
        {
            let mut a = N_VGetArrayPointer(&yy).expect("yy");
            let mut b = N_VGetArrayPointer(&yp).expect("yp");
            let mut c = N_VGetArrayPointer(&id).expect("id");
            for i in 0..y0.len() {
                a[i] = y0[i];
                b[i] = yp0[i];
                c[i] = if differential[i] { 1.0 } else { 0.0 };
            }
        }
        let mem = IDACreate(&ctx).ok_or("IDACreate")?;
        let r = IDAInit(&mem, res_tramp, t0, &yy, &yp);
        if r != 0 {
            return Err(format!("IDAInit {}", r));
        }
        let r = IDASStolerances(&mem, rtol, atol);
        if r != 0 {
            return Err(format!("IDASStolerances {}", r));
        }
        let r = IDASetUserData(&mem, Some(Box::new(IdaUser { f, p: p.to_vec() })));
        if r != 0 {
            return Err(format!("IDASetUserData {}", r));
        }
        let _ = IDASetMaxNumSteps(&mem, maxsteps);
        let _ = IDASetId(&mem, Some(&id));
        let A = SUNDenseMatrix(n, n, &ctx).ok_or("SUNDenseMatrix")?;
        let LS = SUNLinSol_Dense(&yy, &A, &ctx).ok_or("SUNLinSol_Dense")?;
        let r = IDASetLinearSolver(&mem, &LS, Some(&A));
        if r != 0 {
            return Err(format!("IDASetLinearSolver {}", r));
        }
        if calc_ic {
            let r = IDACalcIC(&mem, IDA_YA_YDP_INIT, touts[0]);
            if r != 0 {
                return Err(format!("IDACalcIC {}", r));
            }
        }
        let mut out = Vec::new();
        let mut t: sunrealtype = t0;
        for &tout in touts {
            let r = IDASolve(&mem, tout, &mut t, &yy, &yp, IDA_NORMAL);
            if r < 0 {
                return Err(format!("IDASolve returned {} at t = {}", r, t));
            }
            out.push((N_VGetArrayPointer(&yy).expect("yy").to_vec(), N_VGetArrayPointer(&yp).expect("yp").to_vec()));
        }
        let mut st = Stats::default();
        let _ = IDAGetNumSteps(&mem, &mut st.nsteps);
        let _ = IDAGetNumResEvals(&mem, &mut st.nfevals);
        Ok((out, st))
    }
}
