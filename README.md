\# Monte Carlo Photon Scattering Simulation



A Python simulation of photon transport through a turbid (scattering and absorbing) medium using the Monte Carlo method. Models the physics of light propagation in biological tissue, including anisotropic scattering, Fresnel reflection at the surface boundary, and variance reduction via Russian roulette.



\---



\## Background



When light enters a turbid medium like biological tissue, photons are repeatedly scattered and absorbed rather than traveling in straight lines. Analytically solving the radiative transport equation for these scenarios is often intractable, making Monte Carlo simulation the standard approach.



This simulation launches a large number of photons into a semi-infinite medium and statistically tracks their energy deposition as a function of depth. The output is a \*\*fluence profile\*\* — how much light energy is deposited at each depth — for two different refractive index conditions.



The implementation follows the MCML method described in:



> Wang, L., Jacques, S. L., \& Zheng, L. (1995). MCML — Monte Carlo modeling of light transport in multi-layered tissues. \*Computer Methods and Programs in Biomedicine\*, 47(2), 131–146.



\---



\## Physics



\### Photon Step Length

Step lengths between scattering events are sampled from an exponential distribution using the inverse transform method, consistent with Beer-Lambert attenuation:



$$s = -\\ln(1 - \\xi), \\quad \\xi \\sim \\text{Uniform}(0, 1)$$



\### Henyey-Greenstein Scattering

The deflection angle at each scattering event is sampled from the Henyey-Greenstein phase function, parameterized by the anisotropy factor `g`:



\- `g = 0` → isotropic scattering

\- `g = 0.9` → strongly forward-peaked (used here, typical for tissue)

\- `g = -1` → purely backscattering



\### Fresnel Reflection

When a photon reaches the top surface (z = 0), the Fresnel equations determine the probability of internal reflection vs. escape. Total internal reflection is applied when the angle of incidence exceeds the critical angle (for `n\_rel > 1`).



\### Russian Roulette

To avoid tracking photons with negligibly small weights indefinitely, a roulette scheme terminates low-weight photons (`W < 0.001`) with probability `1 - 1/m`, or boosts their weight by a factor of `m = 10` if they survive. This preserves statistical validity while improving efficiency.



\---



\## Installation



\*\*Requirements:\*\* Python 3.x with NumPy and Matplotlib.



```bash

pip install numpy matplotlib

```



\---



\## Usage



```bash

Monte Carlo.py

```



The script will run two simulations (matched boundary `n=1.0` and tissue-like boundary `n=1.37`) and display a plot of fluence vs. depth when complete. Each simulation runs 1,000,000 photons by default and will print progress every 100,000 photons — expect a few minutes of runtime.



\### Parameters



The `MonteCarlo()` function accepts the following arguments:



| Parameter | Default | Description |

|---|---|---|

| `n\_rel` | \*(required)\* | Refractive index of medium relative to surrounding |

| `numPhotons` | `1\_000\_000` | Number of photons to simulate |

| `binThickness` | `0.005` cm | Depth resolution of absorption bins |

| `BINS` | `3000` | Number of depth bins |

| `mu\_a` | `0.1` cm⁻¹ | Absorption coefficient |

| `mu\_s` | `100` cm⁻¹ | Scattering coefficient |



Example — run a faster simulation with fewer photons:



```python

A, mu\_a, binThickness, BINS = MonteCarlo(n\_rel=1.37, numPhotons=100\_000)

```



\---



\## Output



The simulation produces a semi-log plot of fluence (cm⁻²) vs. depth (cm) for both refractive index cases:



\- \*\*n = 1.0\*\* — matched boundary (no Fresnel reflection at the surface)

\- \*\*n = 1.37\*\* — tissue-like boundary (approximate refractive index of soft tissue)



The higher fluence near the surface for `n = 1.37` reflects increased internal reflection keeping more photon energy trapped within the medium.



\---



\## File Structure



```

.

├── Monte Carlo.py   # Main simulation script

└── README.md

```



\---



\## License



MIT License — feel free to use, modify, and distribute.

