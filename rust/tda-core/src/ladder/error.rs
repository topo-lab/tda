//! The one error type of the crate.

use std::fmt;

/// Why a computation was refused or failed.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum LadderError {
    /// The input is not what the function accepts: a malformed or
    /// non-monotone ladder filtration, a field that is not prime, an index
    /// out of range. The message names the offending item.
    /// Invalid input. An argument fails the documented preconditions.
    InvalidInput(String),
    /// The input was accepted but a mathematical invariant the engine relies
    /// on failed: a decomposition that is not a non-negative integer vector,
    /// a basis that does not exist over the requested field. This is never
    /// expected on valid input; it is reported rather than papered over.
    Inconsistent(String),
}

impl LadderError {
    pub(crate) fn invalid(msg: impl Into<String>) -> Self {
        LadderError::InvalidInput(msg.into())
    }
    pub(crate) fn inconsistent(msg: impl Into<String>) -> Self {
        LadderError::Inconsistent(msg.into())
    }
}

impl fmt::Display for LadderError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            LadderError::InvalidInput(m) => write!(f, "invalid input: {m}"),
            LadderError::Inconsistent(m) => write!(f, "inconsistent result: {m}"),
        }
    }
}

impl std::error::Error for LadderError {}
