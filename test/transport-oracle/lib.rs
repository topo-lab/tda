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
