# dyGiLa
![dyGiLa Logo](https://github.com/dyGiLa/Images/blob/main/reposity-readme-logo-pic.png)

[![Home Page](https://img.shields.io/badge/Home-Website-blue?style=plastic&logo=Google-Chrome&logoColor=white)](https://dygila.github.io)
[![YouTube Channel](https://img.shields.io/badge/YouTube-Channel-red?style=plastic&logo=YouTube&logoColor=white)](https://www.youtube.com/@Superfluid-Field-Sim)
[![Releases](https://img.shields.io/github/v/release/dyGiLa/dyGiLa?style=plastic&logo=GitHub)](https://github.com/dyGiLa/dyGiLa/releases)
[![Contributors](https://img.shields.io/github/contributors/dyGiLa/dyGiLa?style=plastic&logo=GitHub)](https://github.com/dyGiLa/dyGiLa/graphs/contributors)


The dyGiLa project is an effort to apply algorithms of lattice field theory
and enabling GPU-CPU hybrid technologies with C++ fashion for efficient HPC simulation of
large-scale, 3-dimensional tensor-valued p-wave Ginzburg-Landau effective theory.

### Documentation

- [Dependencies and Compilation](https://dygila.github.io/install)

- [Benchmarks](https://dygila.github.io/benchmark)


### Raw HILA slices of the order parameter A

dyGiLa can write slices of A as raw binary, gathered with HILA's `Field::get_slice`
(the `hila` in the names distinguishes this from Ascent's slice extracts), at the same outputs as the in-situ images.
Each slice is gathered whole on rank 0 before writing, so keep to planes or lines:
the whole 512×512×256 lattice would need 4.8 GB there.
The parameter file is read in a fixed order, so these keys must appear exactly where shown.
The key `write_hila_A_slice` is required (set it to `no` to turn this off), directly after `do_spinCurr_slice_extract` (and `spinCurrSlice_params_array`, if read):

```
write_hila_A_slice            yes
hila_ASlice_coord_array       -1, -1, 128, -1, 256, -1   # (x, y, z) per slice; here the z = 128 and y = 256 planes
```

- `hila_ASlice_coord_array` is read only if `write_hila_A_slice` is `yes`. Each slice is an (x, y, z)
  triple of **lattice indices** (not physical coordinates); -1 means the whole range in that
  direction. So `-1, -1, 128` is the plane z = 128, `-1, 10, 20` a line along x, and
  `-1, -1, -1` the whole lattice.
- Files go to `hila-A-slice/hila-A-slice<k>_t-<cycle>.bin` (k = slice number, cycle as in the image
  names); the directory is created if needed. Each site is a 3×3 complex matrix of 4-byte
  floats, row-major with real and imaginary parts interleaved (18 floats, 72 bytes), and sites
  are in lattice order with x fastest. A z-plane of a 512×512×256 lattice is 18.9 MB per output.
- `hila-A-slice/hila-A-slice-info.txt` records the lattice size, `dx` and the slices;
  `hila-A-slice/hila-A-slice-times.txt` has one line `cycle t` per output (appended, so clear it before
  rerunning in the same directory).

In Python, a z-slice reads as
`np.fromfile(f, np.float32).view(np.complex64).reshape(ny, nx, 3, 3)`.

### License

dyGiLa is licensed on under GPL-v2 license. 

### Contributing

We appreciate your willingness to contribute to the dyGiLa project. 