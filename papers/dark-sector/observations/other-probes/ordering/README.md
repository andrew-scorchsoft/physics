# Ordered density spectroscopy and a measured sideband control

The measured input consists of eight averaged heterodyne spectra for a levitated silica nanoparticle. The calculation also evaluates an analytic quantum density commutator and constructs a causal classical model of detector interference. The dark scalar enters the latter theory exercise only.

## Reproduce the fits

Download the 795.81 KB source archive from the [ETH Zurich data release](https://doi.org/10.3929/ethz-b-000738936). The repository lists the licence as “In Copyright – Non-Commercial Use Permitted”. This folder distributes new fit results and code. The original measurements can be obtained from ETH.

```sh
curl --fail --location 'https://www.research-collection.ethz.ch/server/api/core/bitstreams/ba8dd090-521a-48e5-ae45-83892eaa74f7/content' -o fig2abc.zip
OPENBLAS_NUM_THREADS=1 python ordering.py fig2abc.zip --csv results.csv
```

The script needs NumPy and SciPy. It checks the original ZIP SHA-256 of `68e287d5a1007945e3b81121722309ff0852496c20b07a3811638a6f75ed932f`. ETH's recorded MD5 is `cabf98020353682a7ac332594d0a1c6f`.

## Measurements and fit

The 16 rows of `data2b.csv` alternate between frequency from fitted sideband centre (MHz) and normalized heterodyne power. Every four rows provide both sidebands of one detuning, Stokes first. Figure 2b labels the detunings to one decimal place and `data2c.csv` gives the underlying values and the authors' processed occupations. Panel b corresponds to entries two through five in panel c. There are 720 bins per sideband and four detunings. Fit estimates use all available bins within 25 kHz of zero in each released frequency grid. Each pair shares its Lorentzian half-width and has a separate local flat baseline, centre and height for each line. The integrated area is pi times height times half-width. The same-width area ratio is the height ratio. The primary analysis fits the measured spectra in panel b directly. It uses panel c only for comparison with the authors' analysis.

The printed standard errors propagate the local least-squares covariance with a within-sideband Bartlett sandwich estimator out to 12 Fourier-bin lags. The CSV also reports estimates for 24 lags, three alternative windows (15, 20 and 30 kHz) and an alternative that gives the two lines independent widths. Frequency-bin residuals are available. Repeat acquisition time streams and the complete cross-sideband and instrumental error covariance are not part of this input. Conditional standard errors therefore describe this spectral fit only. In particular, they should not replace the authors' wider occupation errors. The 1.13 MHz anti-Stokes occupation estimate is sensitive to the linewidth choice.

## Readout control

Two independent classical noise envelopes enter two measurement channels and the same driven coordinate through a causal Lorentzian susceptibility. The envelopes represent the demodulated bands around a carrier. Real RF outputs can be constructed by adding their complex-conjugate negative-frequency partners. Comparing the two offsets from a nonzero carrier is different from comparing opposite frequencies of a single real time series. The common force contains some of the direct readout noise, with opposite signs. The construction has positive independent noise powers at every setting. After subtracting separately fitted baselines and expressing frequency relative to each centre, the model reproduces both best-fitting excess profiles pointwise to machine precision. This calculation uses the fitted heights to construct the control. It does not use the additional optical calibrations or combined temperature and noise-suppression tests reported by the experimenters.

The fitted dimensional interference coefficients span 0.0147 to 0.0196 kHz. A single shared coefficient gives a conditional chi-square of 10.58 for three degrees of freedom. Freeing linewidths and comparing the two integrated areas divided by four pi gives 8.68 for three degrees of freedom. These summary tests assume independence of the acquired spectra at different detunings. Setting-dependent correlations remain an algebraically exact control. A passive astronomical phase or timing monitor would need a separate source-to-detector model and evidence excluding such instrumental effects before it could measure operator ordering.

## Sources

- [Dania et al., High-purity quantum optomechanics at room temperature](https://doi.org/10.1038/s41567-025-02976-9)
- [Dania, ETH Zurich source data](https://doi.org/10.3929/ethz-b-000738936)
- [Børkje, heterodyne detection and limits to classical interpretations](https://doi.org/10.1103/PhysRevA.94.043816)
- [Aguado and Kouwenhoven, energy-resolved quantum noise detection](https://doi.org/10.1103/PhysRevLett.84.1986)
- [Clerk et al., quantum noise and measurement](https://doi.org/10.1103/RevModPhys.82.1155)
- [NANOGrav 15-year search for deterministic ultralight dark matter signals and other new physics](https://arxiv.org/abs/2306.16219)
