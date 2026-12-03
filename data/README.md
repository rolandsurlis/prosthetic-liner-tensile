# Data

## `force_displacement/Liner_charts_DC(<test>).csv`

One file per test, exported from the testing machine. Rows are in time order. The record includes the zero-force start and the holds at each increment.

| Column | Unit | Description |
|---|---|---|
| `Time` | s | Test time |
| `Displacement` | mm | Crosshead displacement |
| `Standard force` | N | Measured force |

For the ten quasi-static tests, the first data row also holds the specimen metadata, which `model/liner_ifea.jl` reads:

| Column | Unit | Description |
|---|---|---|
| `L0` | mm | Initial gauge length (clamp separation) |
| `t1`–`t6` | mm | Six thickness measurements (see below) |
| `A` | ° | Orientation γ of the loading axis to the longitudinal axis of the liner |

The two rate-test files (`T5V100_60`, `T5V150_60`) contain only the first three columns. Their geometry is given in `specimens.csv`.

The force record starts with a small negative offset before the specimen is loaded. The model script removes it by shifting the displacement to the point where the force first becomes positive (`shiftToZero`).

### Thickness measurements

The model script places the six thicknesses at the corners and mid-edges of the gauge region, in specimen coordinates (x across the width, y along the length, origin at the centre of the gauge region):

| Measurement | Position (x, y) |
|---|---|
| t1 | (−w/2, −L0/2) |
| t2 | (−w/2, 0) |
| t3 | (−w/2, +L0/2) |
| t4 | (+w/2, +L0/2) |
| t5 | (+w/2, 0) |
| t6 | (+w/2, −L0/2) |

## `specimens.csv`

One row per test.

| Column | Unit | Description |
|---|---|---|
| `specimen` | | Test name |
| `file` | | Data file, relative to `data/` |
| `set` | | Orientation set, thickness set, or rate test |
| `gamma_deg` | ° | Orientation γ (0° longitudinal, 90° circumferential) |
| `width_mm` | mm | Nominal width |
| `L0_mm` | mm | Initial gauge length |
| `t1_mm`–`t6_mm` | mm | Thickness measurements |
| `t_mean_mm` | mm | Mean of the six thicknesses |
| `crosshead_speed_mm_per_min` | mm/min | Crosshead speed between increments (or throughout, for rate tests) |
| `max_nominal_stretch` | | Maximum nominal stretch λ = 1 + u/L0 |

The rate tests were carried out on specimen T5, so they share its thickness measurements; their L0 was recorded separately.
