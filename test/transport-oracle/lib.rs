//! Test-only access to the bundled OT solver. The diagram API uses the
//! specialized diagonal matcher. Its independent assignment formulation
//! needs the general solver, which is private to the core crate.
#[path = "../../rust/tda-core/src/distances"]
mod transport {
    pub mod emd;
    pub mod error;
    pub mod persistence;
    pub mod util;
}

pub use transport::{emd, error::OtError, persistence, util};

// Run the bundled solver's own tests with an external LP verifier, leaving
// the shipped sources byte-for-byte identical to their recorded upstream.
#[cfg(test)]
pub(crate) mod certificate {
    use super::emd::EmdResult;
    use topolab_ot::certificate::{self, Claim, Rejection};

    pub(crate) fn verify(
        a: &[f64],
        b: &[f64],
        costs: &[f64],
        result: &EmdResult,
        tolerance: f64,
    ) -> Result<(), Rejection> {
        let claim = Claim {
            plan: &result.plan,
            cost: result.cost,
            u: &result.u,
            v: &result.v,
        };
        certificate::verify(a, b, costs, claim, tolerance)
    }
}
