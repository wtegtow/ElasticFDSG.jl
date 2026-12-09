# Results

After the simulation, [`runsim`](@ref) writes all results to the HDF5 file given by `output_file` in the [settings](config.md#Settings).
[`load_results`](@ref) reads the file back into a nested `Dict`: HDF5 groups become dictionaries, datasets become arrays or values.

```julia
runsim(config, velmod)
results = load_results(config["settings"]["output_file"])
```

## Layout

The layout of a 2D results file; in 3D, `y` is added to all coordinates and fields.

```text
results
├── settings
│   ├── dimension                   2 or 3
│   ├── precision                   "Float32" or "Float64"
│   └── spatial_derivative_order
├── grid
│   ├── x                           (nx)  velocity model coordinates
│   └── z                           (nz)
├── time
│   ├── t_full                      (nt)  times of the stresses
│   ├── t_half                      (nt)  times of the velocities, t_full + dt/2
│   └── dt
├── source
│   ├── location                    (2)
│   ├── dominant_frequency
│   ├── wavelet_center
│   ├── stf                         (nt)  source time function at t_full
│   ├── stf_d1                      (nt)  its time derivative at t_half
│   └── mechanism
│       ├── type                    e.g. "MTensor2D", "Force2D"
│       └── ...                     amplitude and components
├── point_sensors
│   └── group_<i>                   one per point sensor group
│       ├── location                (2, nsensors)
│       └── <field>                 (nsensors, nt)  e.g. vx, vz, sxx
├── das
│   └── fiber_<i>                   one per fiber
│       ├── strain_rate             (nchannels, nt)  at t_half
│       ├── location                (2, nchannels)
│       ├── arc_length              (nchannels)  distance along the fiber
│       ├── gauge_length
│       └── channel_spacing
└── snapshots
    └── snapshot_<i>                one per snapshot group, or per plane
        ├── region                  "full" or "plane"
        ├── plane_axis              planes only: "x", "y" or "z"
        ├── plane_pos               planes only: plane coordinate
        ├── t_full                  (nsnap)
        ├── t_half                  (nsnap)
        ├── coords
        │   ├── x                   (nx)
        │   └── z                   (nz)
        └── fields
            └── <field>             (nx, nz, nsnap)
```

Groups without receivers are missing, e.g. `results["das"]` does not exist if no fiber was defined.

## Time axes

Due to the [staggered time integration](../theory/scheme.md#Time-integration), velocities and stresses are computed at different times:

| Quantity                              | Time axis |
|:--------------------------------------|:----------|
| velocities (`vx`, `vy`, `vz`)          | `t_half`  |
| stresses (`sxx`, …)                   | `t_full`  |
| DAS strain rate                       | `t_half`  |

Snapshots store their own `t_full` and `t_half` for the selected time steps.

## Shapes

| Data                      | 2D                    | 3D                         |
|:--------------------------|:----------------------|:---------------------------|
| point sensor field        | `(nsensors, nt)`      | `(nsensors, nt)`           |
| DAS strain rate           | `(nchannels, nt)`     | `(nchannels, nt)`          |
| full snapshot             | `(nx, nz, nsnap)`     | `(nx, ny, nz, nsnap)`      |
| plane snapshot, ``x`` = const |                   | `(ny, nz, nsnap)`          |
| plane snapshot, ``y`` = const |                   | `(nx, nz, nsnap)`          |
| plane snapshot, ``z`` = const |                   | `(nx, ny, nsnap)`          |

## Example

```julia
results = load_results("output.h5")

# point sensors: vz of all sensors of the first group
t  = results["time"]["t_half"]
vz = results["point_sensors"]["group_1"]["vz"]           # (nsensors, nt)

# DAS: strain rate against distance along the fiber
das = results["das"]["fiber_1"]
sr  = das["strain_rate"]                                 # (nchannels, nt), NaN at the ends
s   = das["arc_length"]

# snapshots: particle velocity magnitude
snap = results["snapshots"]["snapshot_1"]
vmag = sqrt.(snap["fields"]["vx"].^2 .+ snap["fields"]["vz"].^2)   # (nx, nz, nsnap)
```

## Reading results in Python

The file can be read with any HDF5 library. Julia stores arrays in column-major order, so row-major readers such as `h5py` see the dimensions in reverse order:

```python
import h5py

with h5py.File("output.h5", "r") as f:
    t  = f["time/t_half"][:]
    vz = f["point_sensors/group_1/vz"][:]        # (nt, nsensors)
    sr = f["das/fiber_1/strain_rate"][:]         # (nt, nchannels)
    vx = f["snapshots/snapshot_1/fields/vx"][:]  # (nsnap, nz, nx)
```
