#pragma once

#include <sasktran2/source_interface.h>

#include <memory>

namespace sasktran2 {
    class Geometry1D;
    class Geometry2D;
    namespace raytracing {
        class RayTracerBase;
        class RustRayTracer2D;
    } // namespace raytracing
} // namespace sasktran2

namespace sasktran2::curved_column {
    /** Constructs the curved-column multiple-scatter source.  Throws
     *  std::invalid_argument for NSTOKES != 1 or non-spherical geometry. */
    template <int NSTOKES>
    std::unique_ptr<SourceTermInterface<NSTOKES>> make_curved_column_source(
        const sasktran2::raytracing::RayTracerBase& raytracer,
        const sasktran2::Geometry1D& geometry);

    extern template std::unique_ptr<SourceTermInterface<1>>
    make_curved_column_source<1>(const sasktran2::raytracing::RayTracerBase&,
                                 const sasktran2::Geometry1D&);
    extern template std::unique_ptr<SourceTermInterface<3>>
    make_curved_column_source<3>(const sasktran2::raytracing::RayTracerBase&,
                                 const sasktran2::Geometry1D&);

#ifdef SKTRAN_RUST_SUPPORT
    /** The curved-column source on a Geometry2D atmosphere: independent
     *  local columns at in-plane horizontal angles (see
     *  docs/specs/2026-12-09-curved-column-2d-ladder-design.md). */
    template <int NSTOKES>
    std::unique_ptr<SourceTermInterface<NSTOKES>> make_curved_column_source_2d(
        const sasktran2::raytracing::RustRayTracer2D& raytracer,
        const sasktran2::Geometry2D& geometry);

    extern template std::unique_ptr<SourceTermInterface<1>>
    make_curved_column_source_2d<1>(
        const sasktran2::raytracing::RustRayTracer2D&,
        const sasktran2::Geometry2D&);
    extern template std::unique_ptr<SourceTermInterface<3>>
    make_curved_column_source_2d<3>(
        const sasktran2::raytracing::RustRayTracer2D&,
        const sasktran2::Geometry2D&);
#endif
} // namespace sasktran2::curved_column
