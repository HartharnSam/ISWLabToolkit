# plot_timeslices

Create a multi-column, multi-time-panel figure comparing laboratory DigiFlow data and/or SPINS model output. Each column represents one dataset or field; each row represents a selected output time or frame. The function returns axes handles so you can customise the finished figure.

## Syntax 

```matlab
ax = plot_timeslices(ColumnProperties, labelled_columns, ylims)
```

## Inputs

| Argument | Required | Description |
|---|---|---|
| `ColumnProperties` | yes | Cell array, one struct per column. See schema below. |
| `labelled_columns` | no (default: last column only) | Indices of columns that get a colourbar. |
| `ylims` | no (default: `'tight'` per axis) | 2-element y-axis limits applied to every panel. |

## `ColumnProperties` schema

Each element `ColumnProperties{j}` describes a column. All columns must specify the same **number** of entries in `Times`, since the layout is sized using the first column.

### Required fields

| Field | Description |
|---|---|
| `DirectoryName` | Source directory for model data or one/more laboratory data directories. For multiple lab cameras, use a cell array of directory names |
| `Type` | One of `'model'`, `'model_diff'`, `'lab'`. |
| `Times` | Vector of output numbers / frame numbers to plot for this column. **Must be the same length for every column** — `n_times` is taken from column 1 and reused for all columns. |
| `Field` | always | Which field to plot. Options include `'rho'`, `'u'`, `'vorty'`, `'image'`. |
| `c_range` | Two-element colour-axis limits `[minimum maximum]` for this column |
| `xlimits` | Two-element x-axis limits for this column. |

### Conditional/optional fields
| Field | When used | Description |
| --- | --- | --- |
| `ReferenceDirectory` | `model_diff` | Directory containing reference SPINS output. |
| `RefTimes` | `model_diff` | Reference output identifiers corresponding to `Times`. |
| `Index` | `lab` | Channel index in the `.dfi` data; overrides automatic selection based on `Field`. |
| `wildcard` | `lab` | Frame-number placeholder in file names, default `'####'`. |
| `FNameBase` | `lab` | File naming pattern, default `output_####.dfi` for `image` and `piv_####.dfi` otherwise (using the configured wildcard). |
| `FGType` | Optional | Foreground field to draw as contours, or `'quiver'` for vector arrows. See limitations below. |
| `contourlevels` | With contour `FGType` | Vector of contour values. |
| `FieldLabel` | Unrecognised `Field` | Custom colourbar label when the field has no predefined label. |
| `FilterStrength` | `lab` | Sets strength for a Gaussian filter. |

	
### Field selection

Predefined colour maps and labels exist for:

`rho`, `rho_prime`, `u`, `v`, `w`, `vorty`, `image`, `ri`, `diss`, `KE`.

Not all fields are automatically available for every data source. In particular, for `lab` data the automatic channel mapping is currently `image` → 1, `u` → 1, `w` → 2, and `vorty` → 3. For other laboratory fields, provide an explicit `Index` and, if needed, `FieldLabel`.

For `model_diff`, the function subtracts the reference field from the main model field at each corresponding output time. Its colourbar label is prefixed with a delta symbol.

## Output

    
`ax` — cell array of axes handles, one cell per column, each containing the
 per-time axes handles for that column (`s` internally), for further
        customisation after plotting.
   
## Dependencies

`dfiread`, `dfi_grid_read`, `first_frame`, `get_combined_grid`, `get_combined_im`, `spinsgrid2d`, `get_spins_data`, `find_contour`, `vekplot2`, `figure_print_format`, `subplot_labels`, `ntitle`, `cmocean`, `singlecycle`, and `colormap_richardson`. Gaussian filtering uses `imgaussfilt` (Image Processing Toolbox).

## Known issues (open)

- Multi-camera lab support and the quiver overlay are stubbed out / unreachable.
- Directory is `cd`'d into per-column but never restored afterwards.
- Trailing dead code block (slope outline, time-stamp label, grid cropping) still to be cleaned up or reimplemented.

## Example

See `example_plot_timeslices.m` for a worked example constructing
`ColumnProperties` for a two-column (model vs lab) comparison figure.