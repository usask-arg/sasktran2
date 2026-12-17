.. _constituents_api:

Constituents
============

.. autosummary::
    :toctree: generated/

    sasktran2.constituent.Rayleigh
    sasktran2.constituent.VMRAltitudeAbsorber
    sasktran2.constituent.VMRAbsorber2D
    sasktran2.constituent.NumberDensityScatterer
    sasktran2.constituent.NumberDensityScatterer2D
    sasktran2.constituent.ExtinctionScatterer
    sasktran2.constituent.ExtinctionScatterer2D
    sasktran2.constituent.CollisionInducedAbsorber
    sasktran2.constituent.GaussianHeightExtinction
    sasktran2.constituent.MonochromaticVolumeEmissionRate
    sasktran2.constituent.Manual
    sasktran2.continuum.MTCKDContinuum

.. _constituents_api_brdf:

BRDFs
-----
.. autosummary::
    :toctree: generated/

    sasktran2.constituent.LambertianSurface
    sasktran2.constituent.LambertianSurface2D
    sasktran2.constituent.SnowKokhanovsky
    sasktran2.constituent.MODIS

Solar Irradiance Models
-----------------------
.. autosummary::
    :toctree: generated/

    sasktran2.constituent.SolarIrradiance

Emissions
---------
.. autosummary::
    :toctree: generated/

    sasktran2.constituent.O2BandEmissionRate
    sasktran2.constituent.PopulationEmissionRate
    sasktran2.constituent.LineListVolumeEmissionRate
    sasktran2.constituent.SpectralVolumeEmissionRate
    sasktran2.constituent.MetalVolumeEmissionRate
    sasktran2.constituent.FeOVolumeEmissionRate
    sasktran2.constituent.NiOVolumeEmissionRate
    sasktran2.constituent.ThermalEmission
    sasktran2.constituent.SurfaceThermalEmission

Photochemical Models
--------------------
.. autosummary::
    :toctree: generated/

    sasktran2.photchem.models.Yankovsky

Dummy Constituents
------------------
.. autosummary::
    :toctree: generated/

    sasktran2.constituent.AirMassFactor

Constituent Interface
---------------------

.. autosummary::
    :toctree: generated/

    sasktran2.constituent.base.Constituent
    sasktran2.constituent.brdf.WavelengthInterpolatorMixin
