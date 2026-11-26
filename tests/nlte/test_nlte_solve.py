from __future__ import annotations

import numpy as np
import pytest
import xarray as xr
from sasktran2 import nlte

CHAIN = """
[mechanism]
name = "chain"
version = "1"
background = ["O2", "O(3P)"]

[references]
ref = "test"

[[state]]
id = "O(1D)"

[[state]]
id = "O2(b, v=0)"

[[photo_reaction]]
id = "src"
reactant = "O2"
products = ["O(1D)", "O(3P)"]
rate_input = "J"
reference = "ref"

[[reaction]]
id = "o1d_o2"
reactants = ["O(1D)", "O2"]
rate = { law = "constant", value = 1.0e-6, units = "cm3 s-1" }
channels = [{ yield = 0.25, products = ["O2(b)", "O(3P)"] }]
reference = "ref"

[[transition]]
id = "a_band"
upper = "O2(b)"
lower = "O2"
einstein_a_s = 2.0
wavelength_nm = 762.0
reference = "ref"
"""


def _atmosphere():
    altitude = np.array([80.0e3, 90.0e3, 100.0e3])
    return xr.Dataset(
        {
            "temperature_k": ("altitude", np.array([200.0, 190.0, 210.0])),
            "O2": ("altitude", np.array([1.0e20, 1.0e19, 1.0e18])),
            "O(3P)": ("altitude", np.zeros(3)),
            "unused": ("altitude", np.ones(3)),
        },
        coords={"altitude": altitude},
    )


def test_chain_matches_closed_form():
    mechanism = nlte.Mechanism.from_toml(CHAIN)
    atmosphere = _atmosphere()
    j = np.array([1.0e-6, 2.0e-6, 3.0e-6])

    solution = nlte.solve(mechanism, atmosphere, {"J": j})

    o2 = atmosphere["O2"].to_numpy()
    k = 1.0e-12
    o1d = j * o2 / (k * o2)
    o2b = 0.25 * k * o2 * o1d / 2.0
    np.testing.assert_allclose(solution["density"].sel(state="O(1D)"), o1d, rtol=1e-12)
    np.testing.assert_allclose(solution["density"].sel(state="O2(b)"), o2b, rtol=1e-12)
    np.testing.assert_allclose(
        solution["photon_ver"].sel(transition="a_band"), 2.0 * o2b, rtol=1e-12
    )
    assert solution["transition_wavelength_nm"].sel(transition="a_band") == 762.0
    np.testing.assert_array_equal(solution["altitude"], atmosphere["altitude"])
    assert (solution["relative_residual"] < 1e-12).all()


def test_budget_contributions_balance():
    mechanism = nlte.Mechanism.from_toml(CHAIN)
    solution = nlte.solve(mechanism, _atmosphere(), {"J": np.full(3, 1.0e-6)})

    o2b = nlte.budget(mechanism, solution, "O2(b)")

    assert list(o2b["process"].values) == ["o1d_o2", "a_band"]
    np.testing.assert_allclose(o2b.sum("process"), 0.0, atol=1e-9 * o2b.max())
    with pytest.raises(ValueError, match="not a state"):
        nlte.budget(mechanism, solution, "O2")


def test_missing_inputs_raise_value_error():
    mechanism = nlte.Mechanism.from_toml(CHAIN)
    atmosphere = _atmosphere().drop_vars("O2")

    with pytest.raises(ValueError, match="O2"):
        nlte.solve(mechanism, atmosphere, {"J": np.ones(3)})
    with pytest.raises(ValueError, match="J"):
        nlte.solve(mechanism, _atmosphere(), {})


def test_invalid_mechanism_raises_value_error():
    with pytest.raises(ValueError, match="'O3'"):
        nlte.Mechanism.from_toml(CHAIN.replace('["O(1D)", "O2"]', '["O(1D)", "O3"]'))


def test_bundled_oxygen_mechanisms():
    assert sorted(nlte.Mechanism.bundled_names()) == ["oxygen", "oxygen_green"]
    mechanism = nlte.Mechanism.bundled("oxygen")

    assert mechanism.states == [
        "O(1D)",
        *(f"O2(b{'' if v == 0 else f', v={v}'})" for v in range(3)),
        *(f"O2(a{'' if v == 0 else f', v={v}'})" for v in range(6)),
        "O2(barth, b)",
    ]
    assert mechanism.background == ["O2", "O3", "N2", "CO2", "O(3P)", "M"]
    assert "J_O3_O1D_A0" in mechanism.rate_inputs
    assert {"jpl19", "ym2019", "hitran", "mcdade1986"} <= set(mechanism.references)
    assert "11 states" in repr(mechanism)

    green = nlte.Mechanism.bundled("oxygen_green")
    assert green.states == ["O2(barth)", "O(1S)"]
    assert "O2(a)" in green.background


def test_barth_o2b_matches_mcdade():
    mechanism = nlte.Mechanism.bundled("oxygen")
    temperature = np.array([190.0, 200.0])
    n = np.array([5e19, 1e19])
    o, o2 = np.array([3e17, 5e17]), 0.21 * n
    column = xr.Dataset(
        {
            "temperature_k": ("altitude", temperature),
            "O2": ("altitude", o2),
            "O3": ("altitude", np.zeros(2)),
            "N2": ("altitude", 0.78 * n),
            "CO2": ("altitude", np.zeros(2)),
            "O(3P)": ("altitude", o),
            "M": ("altitude", n),
        },
        coords={"altitude": [85e3, 95e3]},
    )
    rates = {name: np.zeros(2) for name in mechanism.rate_inputs}
    solution = nlte.solve(mechanism, column, rates)
    budget = nlte.budget(mechanism, solution, "O2(b)")
    cm = 1e-6
    # McDade et al. (1986): k1 [O]^2 [M] [O2] / (C_O2 [O2] + C_O [O]).
    expected = (
        4.7e-33
        * (300 / temperature) ** 2
        * (o * cm) ** 2
        * n
        * cm
        * o2
        * cm
        / (6.6 * o2 * cm + 19.1 * o * cm)
    )
    np.testing.assert_allclose(
        budget.sel(process="barth_o2b") * cm, expected, rtol=1e-6
    )


def test_optional_rate_inputs_default_to_zero():
    oxygen = nlte.Mechanism.bundled("oxygen")
    green = nlte.Mechanism.bundled("oxygen_green")
    assert oxygen.optional_rate_inputs == ["P_O1D_ION"]
    assert green.optional_rate_inputs == ["P_O1S_ION"]
    # The emitted lines are at the transitions' vacuum wavelengths.
    z = np.array([90e3])
    column = xr.Dataset(
        {
            "temperature_k": ("altitude", [200.0]),
            "O2": ("altitude", [2e18]),
            "N2": ("altitude", [8e18]),
            "O(3P)": ("altitude", [5e17]),
            "M": ("altitude", [1e19]),
            "O2(a)": ("altitude", [1e15]),
        },
        coords={"altitude": z},
    )
    solution = nlte.solve(green, column, {"J_O2_O1S": np.array([1e-9])})
    wavelength = solution["transition_wavelength_nm"].sel(transition="o1s_green_line")
    np.testing.assert_allclose(wavelength, 557.8888)
    with_zero = nlte.solve(
        green, column, {"J_O2_O1S": np.array([1e-9]), "P_O1S_ION": np.zeros(1)}
    )
    xr.testing.assert_identical(solution["density"], with_zero["density"])


def test_rates_on_a_different_grid_are_rejected():
    mechanism = nlte.Mechanism.bundled("oxygen_green")
    z = np.array([90e3, 95e3])
    column = xr.Dataset(
        {
            "temperature_k": ("altitude", [200.0, 200.0]),
            "O2": ("altitude", [2e18, 1e18]),
            "N2": ("altitude", [8e18, 4e18]),
            "O(3P)": ("altitude", [5e17, 5e17]),
            "M": ("altitude", [1e19, 5e18]),
            "O2(a)": ("altitude", [1e15, 1e15]),
        },
        coords={"altitude": z},
    )
    shifted = xr.Dataset(
        {"J_O2_O1S": ("altitude", [1e-9, 2e-9])}, coords={"altitude": z + 5e3}
    )
    with pytest.raises(ValueError, match="different 'altitude' grid"):
        nlte.solve(mechanism, column, shifted)
    nlte.solve(mechanism, column, shifted.assign_coords(altitude=z))
