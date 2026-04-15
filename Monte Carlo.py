#!/usr/bin/env python
# coding: utf-8

"""
Monte Carlo Simulation of Photon Scattering in Turbid Media
============================================================
Simulates photon transport through a scattering and absorbing medium using
the Monte Carlo method. Models Henyey-Greenstein anisotropic scattering,
Fresnel reflection at the surface boundary, and Russian roulette for
variance reduction.

Based on the MCML method described in:
    Wang, L., Jacques, S. L., & Zheng, L. (1995).
    MCML - Monte Carlo modeling of light transport in multi-layered tissues.
    Computer Methods and Programs in Biomedicine, 47(2), 131-146.

Usage:
    python photon_scattering.py

Dependencies:
    numpy, matplotlib
"""

import numpy as np
import matplotlib.pyplot as plt


def transformed_sample(size=1):
    """
    Draw a photon free-path step length using the inverse transform method.

    Samples from an exponential distribution with unit mean, which represents
    the dimensionless distance a photon travels before the next interaction
    event in a medium with total attenuation coefficient mu_t. The actual
    physical step length is obtained by dividing by mu_t.

    Parameters
    ----------
    size : int, optional
        Number of samples to draw (default is 1).

    Returns
    -------
    numpy.ndarray or float
        Sampled step length(s) drawn from Exp(1).
    """
    return -np.log(1 - np.random.uniform(0, 1, size))


def scatter_direction(g, ux, uy, uz):
    """
    Compute a new photon direction after a scattering event.

    Uses the Henyey-Greenstein phase function to sample the deflection angle
    (theta) and a uniformly sampled azimuthal angle (phi) to update the
    photon's unit direction vector.

    Parameters
    ----------
    g : float
        Anisotropy factor, in the range [-1, 1].
        g = 0  -> isotropic scattering
        g > 0  -> forward-peaked scattering
        g < 0  -> backward-peaked scattering
    ux : float
        x-component of the current unit direction vector.
    uy : float
        y-component of the current unit direction vector.
    uz : float
        z-component of the current unit direction vector.

    Returns
    -------
    ux_new : float
        x-component of the new unit direction vector.
    uy_new : float
        y-component of the new unit direction vector.
    uz_new : float
        z-component of the new unit direction vector.
    """
    if g == 0:
        cos_theta = 2 * np.random.rand() - 1
    else:
        temp = (1 - g ** 2) / (1 - g + 2 * g * np.random.rand())
        cos_theta = (1 + g ** 2 - temp ** 2) / (2 * g)
    sin_theta = np.sqrt(1 - cos_theta ** 2)

    phi = 2 * np.pi * np.random.rand()
    sin_phi, cos_phi = np.sin(phi), np.cos(phi)

    if np.abs(uz) > 0.99999:
        # Near-vertical direction: use simplified rotation
        ux_new = sin_theta * cos_phi
        uy_new = sin_theta * sin_phi
        uz_new = cos_theta * np.sign(uz)
    else:
        denom = np.sqrt(1 - uz ** 2)
        ux_new = sin_theta * (ux * uz * cos_phi - uy * sin_phi) / denom + ux * cos_theta
        uy_new = sin_theta * (uy * uz * cos_phi + ux * sin_phi) / denom + uy * cos_theta
        uz_new = -denom * sin_theta * cos_phi + uz * cos_theta

    return ux_new, uy_new, uz_new


def MonteCarlo(n_rel, numPhotons=1000000, binThickness=0.005, BINS=3000, mu_a=0.1, mu_s=100):
    """
    Run a Monte Carlo simulation of photon transport in a turbid medium.

    Launches photons into a scattering/absorbing half-space and tracks their
    energy deposition as a function of depth. Accounts for specular reflection
    at the air-medium interface, Fresnel reflection when photons attempt to
    exit the medium, anisotropic Henyey-Greenstein scattering, and Russian
    roulette termination for low-weight photons.

    Parameters
    ----------
    n_rel : float
        Refractive index of the medium relative to the surrounding medium
        (e.g., 1.37 for tissue relative to air). Use 1.0 for a matched
        boundary with no Fresnel reflection.
    numPhotons : int, optional
        Number of photons to simulate (default: 1,000,000).
    binThickness : float, optional
        Thickness of each depth bin in cm (default: 0.005 cm).
    BINS : int, optional
        Total number of depth bins (default: 3000).
    mu_a : float, optional
        Absorption coefficient in cm^-1 (default: 0.1 cm^-1).
    mu_s : float, optional
        Scattering coefficient in cm^-1 (default: 100 cm^-1).

    Returns
    -------
    A : numpy.ndarray of shape (BINS,)
        Absorbed energy per photon as a function of depth bin.
    mu_a : float
        Absorption coefficient used in the simulation (cm^-1).
    binThickness : float
        Thickness of each depth bin (cm).
    BINS : int
        Total number of depth bins.

    Notes
    -----
    - The step size is sampled in units of mean free paths (1/mu_t) and
      converted to cm implicitly via the bin indexing.
    - g = 0.9 (forward-peaked scattering) and m = 10 (roulette multiplier)
      are set as reasonable defaults for biological tissue and are hardcoded
      internally.
    - Progress is printed every 100,000 photons.
    """
    mu_t = mu_a + mu_s
    bins_per = 1 / (binThickness * mu_t)  # Bins per mean free path
    A = np.zeros(BINS)

    # Specular reflectance at the surface (Fresnel, normal incidence)
    Rspec = ((1 - n_rel) / (1 + n_rel)) ** 2

    g = 0.9   # Henyey-Greenstein anisotropy factor (forward-peaked, typical for tissue)
    m = 10    # Roulette survival multiplier

    # Critical angle for total internal reflection (only relevant if n_rel > 1)
    critA = np.arcsin(1.0 / n_rel) if n_rel > 1.0 else np.pi / 2

    for p in range(numPhotons):
        if p % 100000 == 0:
            print(f"Photon {p} / {numPhotons}")

        W = 1 - Rspec          # Initial weight accounts for surface specular loss
        x, y, z = 0.0, 0.0, 0.0
        ux, uy, uz = 0.0, 0.0, 1.0  # Launch direction: straight down (+z)
        alive = True

        while alive:
            # Sample step length and move photon
            s = transformed_sample()
            x += s * ux
            y += s * uy
            z += s * uz

            # --- Surface boundary: photon has crossed z = 0 (top surface) ---
            if z <= 0:
                z = np.abs(z)  # Reflect position back into medium
                alphai = np.arccos(np.abs(uz))

                if n_rel > 1.0 and alphai > critA:
                    # Total internal reflection
                    RefFres = 1.0
                else:
                    alphat = np.arcsin(n_rel * np.sin(alphai))
                    RefFres = 0.5 * (
                        (np.sin(alphai - alphat) / np.sin(alphai + alphat)) ** 2 +
                        (np.tan(alphai - alphat) / np.tan(alphai + alphat)) ** 2
                    )

                if np.random.uniform() <= RefFres:
                    # Photon is internally reflected; flip z-direction downward
                    uz = np.abs(uz)
                else:
                    # Photon escapes the medium
                    alive = False

            # --- Absorption and scattering ---
            if alive:
                the_bin = np.clip(int(z * bins_per), 0, BINS - 1)
                PercentScat = mu_s / mu_t

                # Deposit absorbed fraction of weight into the current depth bin
                A[the_bin] += (1 - PercentScat) * W
                W *= PercentScat

                # Update direction via Henyey-Greenstein scattering
                ux, uy, uz = scatter_direction(g, ux, uy, uz)

                # --- Russian roulette for low-weight photons ---
                if W < 0.001:
                    if np.random.uniform() <= 1 / m:
                        W *= m   # Photon survives with boosted weight
                    else:
                        alive = False  # Photon terminated

    A /= numPhotons  # Normalize by number of launched photons

    return A, mu_a, binThickness, BINS


# --- Run simulations for two refractive indices ---
A1, mu_a, binThickness, BINS = MonteCarlo(1.0)
A137, mu_a, binThickness, BINS = MonteCarlo(1.37)

# --- Compute fluence from absorbed energy ---
Fluence = np.abs(A1) / mu_a
Fluence137 = np.abs(A137) / mu_a
zDepth = np.arange(0, binThickness * BINS, binThickness)

# --- Plot fluence vs depth ---
plt.figure()
plt.semilogy(zDepth, Fluence[:len(zDepth)], label='n=1')
plt.semilogy(zDepth, Fluence137[:len(zDepth)], label='n=1.37')
plt.grid(True)
plt.xlim(0.001, 1)
plt.ylim(10**-3, 10**-1.5)
plt.xlabel('Depth z (cm)')
plt.ylabel('Fluence')
plt.title('Monte Carlo Photon Fluence vs. Depth')
plt.legend()
plt.show()