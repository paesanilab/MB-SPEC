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

To cite MB-SPEC itself, use [CITATION.cff](CITATION.cff).

### Theory and methods

1. [Medders and Paesani, J. Chem. Theory Comput. 9, 4844 (2013)](https://doi.org/10.1021/ct400696d)
2. [Medders and Paesani, J. Chem. Theory Comput. 11, 1145 (2015)](https://doi.org/10.1021/ct501131j)
3. [Medders and Paesani, J. Chem. Phys. 142, 212411 (2015)](https://doi.org/10.1063/1.4916629)
4. [Straight and Paesani, J. Phys. Chem. B 120, 8539 (2016)](https://doi.org/10.1021/acs.jpcb.6b02366)
5. [Ohno, Wang, Paesani, Skinner, and Geiger, J. Phys. Chem. A 122, 4457 (2018)](https://doi.org/10.1021/acs.jpca.8b02802)

### Applications

1. [Medders and Paesani, J. Am. Chem. Soc. 138, 3912 (2016)](https://doi.org/10.1021/jacs.6b00893)
2. [Moberg, Straight, Knight, and Paesani, J. Phys. Chem. Lett. 8, 2579 (2017)](https://doi.org/10.1021/acs.jpclett.7b01106)
3. [Reddy, Moberg, Straight, and Paesani, J. Chem. Phys. 147, 244504 (2017)](https://doi.org/10.1063/1.5006480)
4. [Moberg, Straight, and Paesani, J. Phys. Chem. B 122, 4356 (2018)](https://doi.org/10.1021/acs.jpcb.8b01726)
5. [Moberg, Sharp, and Paesani, J. Phys. Chem. B 122, 10572 (2018)](https://doi.org/10.1021/acs.jpcb.8b08380)
6. [Hunter, Shakib, and Paesani, J. Phys. Chem. B 122, 10754 (2018)](https://doi.org/10.1021/acs.jpcb.8b09910)
7. [Reddy, Thiraux, Wellen Rudd, Lin, Adel, Joutsuka, Geiger, Allen, Morita, and Paesani, Chem 4, 1629 (2018)](https://doi.org/10.1016/j.chempr.2018.04.007)
8. [Sengupta, Moberg, Paesani, and Tyrode, J. Phys. Chem. Lett. 9, 6744 (2018)](https://doi.org/10.1021/acs.jpclett.8b03069)
9. [Sun, Tang, Imoto, Moberg, Ohto, Paesani, Bonn, Backus, and Nagata, Phys. Rev. Lett. 121, 246101 (2018)](https://doi.org/10.1103/PhysRevLett.121.246101)
10. [Hudait, Moberg, Qiu, Odendahl, Paesani, and Molinero, Proc. Natl. Acad. Sci. U.S.A. 115, 8266 (2018)](https://doi.org/10.1073/pnas.1806996115)
11. [Moberg, Li, Reddy, and Paesani, J. Chem. Phys. 150, 034701 (2019)](https://doi.org/10.1063/1.5072754)
12. [Moberg, Becker, Dierking, Zurheide, Bandow, Buck, Hudait, Molinero, Paesani, and Zeuch, Proc. Natl. Acad. Sci. U.S.A. 116, 24413 (2019)](https://doi.org/10.1073/pnas.1914254116)
13. [Rashmi and Paesani, J. Am. Chem. Soc. 147, 1903 (2025)](https://doi.org/10.1021/jacs.4c14610)
14. [Rashmi, Balogun, Azom, Agnew, Kumar, and Paesani, ACS Nano 19, 4876 (2025)](https://doi.org/10.1021/acsnano.4c16486)
15. [Agnew, Savoj, Rashmi, Savala, and Paesani, J. Phys. Chem. B 129, 6584 (2025)](https://doi.org/10.1021/acs.jpcb.5c02745)
16. [Rashmi, Savala, Agnew, Savoj, and Paesani, J. Phys. Chem. B 129, 7301 (2025)](https://doi.org/10.1021/acs.jpcb.5c02697)
17. [Dick, Rashmi, Agnew, Saha, Zhu, Kirchner, and Paesani, ACS Nano 20, 1304 (2026)](https://doi.org/10.1021/acsnano.5c17458)
18. [Balogun, Rashmi, Azom, Kumar, and Paesani, J. Phys. Chem. Lett. 17, 2464 (2026)](https://doi.org/10.1021/acs.jpclett.6c00088)
19. [Rashmi, Chiang, Nagata, Bonn, and Paesani, J. Phys. Chem. Lett. 17, 3013 (2026)](https://doi.org/10.1021/acs.jpclett.5c04057)
20. [Solomon, Rashmi, Zhou, and Paesani, J. Phys. Chem. A 130, 6933 (2026)](https://doi.org/10.1021/acs.jpca.6c03895)

## Contributors

Gregory R. Medders, Daniel R. Moberg, Kelly M. Hunter, Zoe A. Solomon, Henry Agnew, and Richa Rashmi contributed to the development of MB-SPEC.
