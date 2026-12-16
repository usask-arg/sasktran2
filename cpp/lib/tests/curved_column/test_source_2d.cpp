#include <sasktran2.h>
#include <sasktran2/test_helper.h>

#include <cmath>
#include <memory>
#include <stdexcept>

#ifdef SKTRAN_RUST_SUPPORT
namespace {
    constexpr int kAltitudes = 21;
    constexpr int kHorizontal = 7;

    sasktran2::Geometry2D make_geometry() {
        Eigen::VectorXd altitudes =
            Eigen::VectorXd::LinSpaced(kAltitudes, 0.0, 60000.0);
        Eigen::VectorXd horizontal =
            Eigen::VectorXd::LinSpaced(kHorizontal, -0.3, 0.3);
        return sasktran2::Geometry2D(0.6, 0.0, 6372000.0, std::move(altitudes),
                                     std::move(horizontal),
                                     sasktran2::grids::interpolation::linear);
    }

    sasktran2::Config make_config() {
        sasktran2::Config config;
        config.set_num_threads(1);
        config.set_single_scatter_source(
            sasktran2::Config::SingleScatterSource::exact);
        config.set_multiple_scatter_source(
            sasktran2::Config::MultipleScatterSource::curved_column);
        config.set_num_do_streams(8);
        config.set_num_do_sza(5);
        config.set_num_singlescatter_moments(8);
        config.set_apply_delta_scaling(false);
        return config;
    }

    void make_viewing(
        sasktran2::viewinggeometry::ViewingGeometryContainer& viewing) {
        // two ground views at different places, and a limb view
        viewing.observer_rays().emplace_back(
            std::make_unique<sasktran2::viewinggeometry::GroundViewingSolar>(
                0.6, 0.0, 0.8, 200000.0));
        viewing.observer_rays().emplace_back(
            std::make_unique<sasktran2::viewinggeometry::GroundViewingSolar>(
                0.6, 3.0, 0.5, 200000.0));
        viewing.observer_rays().emplace_back(
            std::make_unique<sasktran2::viewinggeometry::TangentAltitudeSolar>(
                15000.0, 0.3, 200000.0, 0.6));
    }

    /** Rayleigh-like optics whose extinction grows along the plane. */
    void fill(sasktran2::atmosphere::Atmosphere<1>& atmosphere,
              const sasktran2::Geometry2D& geometry) {
        atmosphere.storage().leg_coeff.setZero();
        for (int h = 0; h < kHorizontal; ++h) {
            for (int a = 0; a < kAltitudes; ++a) {
                const int p = geometry.location_index(a, h);
                atmosphere.storage().total_extinction(p, 0) =
                    2.0e-5 * std::exp(-3000.0 * a / 8000.0) * (1.0 + 0.1 * h);
                atmosphere.storage().ssa(p, 0) = 0.95 - 0.01 * h;
                atmosphere.storage().leg_coeff(0, p, 0) = 1.0;
                atmosphere.storage().leg_coeff(2, p, 0) = 0.5;
            }
        }
    }

    Eigen::VectorXd radiance(const sasktran2::Geometry2D& geometry,
                             const sasktran2::Config& config,
                             sasktran2::atmosphere::Atmosphere<1>& atmosphere) {
        sasktran2::viewinggeometry::ViewingGeometryContainer viewing;
        make_viewing(viewing);
        Sasktran2<1> engine(config, &geometry, viewing);
        sasktran2::OutputIdealDense<1> output;
        engine.calculate_radiance(atmosphere, output);
        return output.radiance().value;
    }
} // namespace

TEST_CASE("Geometry2D curved column: a uniform spatial albedo is the "
          "Lambertian surface",
          "[curved_column][geometry2d]") {
    const auto geometry = make_geometry();
    const auto config = make_config();
    sasktran2::atmosphere::Atmosphere<1> uniform(1, geometry, config, false);
    fill(uniform, geometry);
    uniform.surface().brdf_args().row(0).setConstant(0.3);
    const Eigen::VectorXd expected = radiance(geometry, config, uniform);

    sasktran2::atmosphere::Atmosphere<1> spatial(1, geometry, config, false);
    fill(spatial, geometry);
    spatial.surface().brdf_args().row(0).setConstant(0.05);
    spatial.surface().set_spatial_lambertian_albedo(
        Eigen::MatrixXd::Constant(kHorizontal, 1, 0.3));
    const Eigen::VectorXd actual = radiance(geometry, config, spatial);

    REQUIRE(expected.allFinite());
    REQUIRE((expected.array() > 0.0).all());
    REQUIRE(((actual - expected).array().abs() / expected.array()).maxCoeff() <
            1e-10);
}

TEST_CASE("Geometry2D curved column: the spatial albedo is local",
          "[curved_column][geometry2d]") {
    const auto geometry = make_geometry();
    const auto config = make_config();
    auto with_albedo = [&](const Eigen::MatrixXd& albedo) {
        sasktran2::atmosphere::Atmosphere<1> atmosphere(1, geometry, config,
                                                        false);
        fill(atmosphere, geometry);
        atmosphere.surface().set_spatial_lambertian_albedo(albedo);
        return radiance(geometry, config, atmosphere);
    };
    const Eigen::VectorXd low =
        with_albedo(Eigen::MatrixXd::Constant(kHorizontal, 1, 0.1));
    const Eigen::VectorXd high =
        with_albedo(Eigen::MatrixXd::Constant(kHorizontal, 1, 0.5));
    Eigen::MatrixXd ramp(kHorizontal, 1);
    ramp.col(0) = Eigen::VectorXd::LinSpaced(kHorizontal, 0.1, 0.5);
    const Eigen::VectorXd mixed = with_albedo(ramp);
    for (int i = 0; i < low.size(); ++i) {
        CAPTURE(i);
        REQUIRE(mixed(i) > low(i));
        REQUIRE(mixed(i) < high(i));
    }
}

TEST_CASE("Geometry2D curved column: the Jacobian matches central "
          "differences",
          "[curved_column][geometry2d]") {
    const auto geometry = make_geometry();
    const auto config = make_config();
    Eigen::MatrixXd albedo(kHorizontal, 1);
    albedo.col(0) = Eigen::VectorXd::LinSpaced(kHorizontal, 0.1, 0.4);
    auto build = [&](bool derivatives) {
        auto atmosphere =
            std::make_unique<sasktran2::atmosphere::Atmosphere<1>>(
                1, geometry, config, derivatives);
        fill(*atmosphere, geometry);
        atmosphere->surface().set_spatial_lambertian_albedo(albedo);
        return atmosphere;
    };
    auto analytic = build(true);
    sasktran2::viewinggeometry::ViewingGeometryContainer viewing;
    make_viewing(viewing);
    Sasktran2<1> engine(config, &geometry, viewing);
    sasktran2::OutputIdealDense<1> output;
    engine.calculate_radiance(*analytic, output);
    const auto& jacobian = output.radiance().deriv;

    const int size = static_cast<int>(geometry.size());
    // extinction and ssa near the ground views and the tangent point, and
    // the albedo nodes the ground views see
    const int centre = kHorizontal / 2;
    const std::vector<int> locations = {geometry.location_index(2, centre),
                                        geometry.location_index(4, centre + 1),
                                        geometry.location_index(1, 1)};
    for (int which = 0; which < 3; ++which) {
        for (int p : locations) {
            CAPTURE(which, p);
            auto perturbed = [&](double step) {
                auto atmosphere = build(false);
                if (which == 0) {
                    atmosphere->storage().total_extinction(p, 0) += step;
                } else if (which == 1) {
                    atmosphere->storage().ssa(p, 0) += step;
                }
                return radiance(geometry, config, *atmosphere);
            };
            const double step =
                which == 0 ? 1e-3 * analytic->storage().total_extinction(p, 0)
                           : 1e-4;
            if (which == 2) {
                break; // the albedo below
            }
            const Eigen::VectorXd difference =
                (perturbed(step) - perturbed(-step)) / (2.0 * step);
            const int column = which * size + p;
            for (int i = 0; i < difference.size(); ++i) {
                CAPTURE(i, difference(i), jacobian(i, column));
                REQUIRE(std::abs(jacobian(i, column) - difference(i)) <=
                        1e-5 * difference.cwiseAbs().maxCoeff() + 1e-14);
            }
        }
    }
    const int surface_start = analytic->surface_deriv_start_index();
    for (int h = 0; h < kHorizontal; ++h) {
        CAPTURE(h);
        auto perturbed = [&](double step) {
            Eigen::MatrixXd shifted = albedo;
            shifted(h, 0) += step;
            auto atmosphere = build(false);
            atmosphere->surface().set_spatial_lambertian_albedo(shifted);
            return radiance(geometry, config, *atmosphere);
        };
        const Eigen::VectorXd difference =
            (perturbed(1e-3) - perturbed(-1e-3)) / 2e-3;
        for (int i = 0; i < difference.size(); ++i) {
            CAPTURE(i, difference(i), jacobian(i, surface_start + h));
            REQUIRE(std::abs(jacobian(i, surface_start + h) - difference(i)) <=
                    1e-6 * output.radiance().value.cwiseAbs().maxCoeff());
        }
    }
}
#endif
