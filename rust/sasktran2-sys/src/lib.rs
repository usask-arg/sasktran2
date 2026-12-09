// sasktran2-core is linked into the C++ library through the build script (it
// provides the cxx bridge and DEP_SASKTRAN2_CORE_* metadata), not used from Rust.
use sasktran2_core as _;

pub mod ffi;
