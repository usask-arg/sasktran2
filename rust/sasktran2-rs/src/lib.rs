#![cfg_attr(feature = "simd", feature(portable_simd))]
extern crate sasktran2_core;

pub mod math;
pub mod threading;

pub mod atmosphere;
pub mod bindings;
pub mod constituent;
pub mod continuum;
pub mod emission;
pub mod interpolation;
pub mod optical;
pub mod photchem;
pub mod prelude;
pub mod util;
