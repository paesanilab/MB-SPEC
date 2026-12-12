# MB-SPEC v1.0.1-beta

MB-SPEC calculates vibrational spectra from molecular dynamics trajectories,
including those generated with MB-pol and other MB-nrg models. It supports
infrared (IR), Raman, sum-frequency generation (SFG), and velocity power spectra.
For water, MB-SPEC includes built-in many-body dipole moment (MB-$`\mu`$) and
polarizability (MB-$`\alpha`$) surfaces that can be applied to compatible
trajectories generated with any potential energy surface.

## Installation

On Ubuntu, install the dependencies for the default GCC and LAPACKE build.

```bash
sudo apt-get update
sudo apt-get install g++ make autoconf automake pkgconf liblapacke-dev
```

From the source directory, build MB-SPEC and install its programs in `./bin/`.

```bash
autoreconf -fi  # Skip this step for a release tarball.
./configure
make -j4
make install
```

To validate the build, run `make check` from the same directory. It runs the
unit tests and trajectory regression suites.

For Intel MKL, custom install paths, and other build options, see the
[installation guide](Installation.md).

## Quickstart

From the source directory, calculate an IR spectrum for the bundled ten-frame
water trajectory.

```bash
export PATH="$PWD/bin:$PATH"
example="src/unittests/inputs"
config="$example/ir-quickstart.json"
OMP_NUM_THREADS=1 ir-dipole "$example/bulk-water.xyz" "$config" > dipole.dat
ir-response dipole.dat "$config" > response.dat
ir-spectrum response.dat "$config" > spectrum.dat
```

The final result is `spectrum.dat`, with four rows of wavenumber and IR
intensity, both in cm⁻¹. The intermediate files are `dipole.dat` and
`response.dat`.

## Workflows

For your own trajectory, use the [JSON templates](json_template/) and the
guide for your workflow.

- [Infrared](src/infrared/README.md)
- [Raman](src/raman/README.md)
- [Sum-frequency generation and Fresnel correction](src/sfg/README.md)
- [Velocity power spectra](src/power/README.md)

## References

The following publications describe the theoretical foundations of MB-SPEC and selected applications in vibrational spectroscopy.

1. Medders and Paesani, J. Chem. Theory Comput. 9, 4844 (2013)
2. Medders and Paesani, J. Chem. Theory Comput. 11, 1145 (2015)
3. Medders and Paesani, J. Chem. Phys. 142, 212411 (2015)
4. Medders and Paesani, J. Am. Chem. Soc. 138, 3912 (2016)
5. Straight and Paesani, J. Phys. Chem. B 120, 8359 (2016)
6. Moberg, Straight, Knight, and Paesani, J. Phys. Chem. Lett. 8, 2579 (2017)
7. Reddy, Moberg, Straight, and Paesani, J. Chem. Phys. 147, 244504 (2017)
8. Moberg, Straight, and Paesani, J. Phys. Chem. B 122, 4356 (2018)
9. Moberg, Sharp, and Paesani, J. Phys. Chem. B 122, 10572 (2018)
10. Hunter, Shakib, and Paesani, J. Phys. Chem. B 122, 10754 (2018)
11. Reddy, Thiraux, Rudd, Lin, Adel, Joutsuka, Geiger, Allen, Morita, and Paesani, Chem 4, 1629 (2018)
12. Sengupta, Moberg, Paesani, and Tyrode, J. Phys. Chem. Lett. 9, 6744 (2018)
13. Ohno, Wang, Paesani, Skinner, and Geiger, J. Phys. Chem. A 122, 4457 (2018)
14. Sun, Tang, Imoto, Moberg, Ohto, Paesani, Bonn, Backus, and Nagata, Phys. Rev. Lett. 121, 246101 (2018)
15. Hudait, Moberg, Qiu, Odendahla, Paesani, and Molinero, Proc. Natl. Acad. Sci. U.S.A. 115, 8266 (2018)
16. Moberg, Li, Reddy, and Paesani, J. Chem. Phys. 150, 034701 (2019)
17. Moberg, Becker, Dierking, Zurheide, Bandow, Buck, Hudait, Molinero, Paesania, and Zeuch, Proc. Natl. Acad. Sci. U.S.A. 116, 24413 (2019)
18. Rashmi and Paesani, J. Am. Chem. Soc. 147, 1903 (2025)
19. Rashmi, Balogun, Azom, Agnew, Kumar, and Paesani, ACS Nano 19, 4876 (2025)
20. Agnew, Savoj, Rashmi, Savala, and Paesani, J. Phys. Chem. B 129, 6584 (2025)
21. Rashmi, Savala, Agnew, Savoj, and Paesani, J. Phys. Chem. B 129, 7301 (2025)
22. Dick, Rashmi, Agnew, Saha, Zhu, Kirchner, and Paesani, ACS Nano 20, 1304 (2026)
23. Balogun, Rashmi, Azom, Kumar, and Paesani, J. Phys. Chem. Lett. 17, 2464 (2026)
24. Rashmi, Chiang, Nagata, Bonn, and Paesani, J. Phys. Chem. Lett. 17 3013 (2026)
25. Solomon, Rashmi, Zhou, and Paesani, J. Phys. Chem. A 130, 6933 (2026)

## Contributors

Gregory R. Medders, Daniel R. Moberg, Kelly M. Hunter, Zoe A. Solomon, Henry Agnew, and Richa Rashmi contributed to the development of MB-SPEC.
