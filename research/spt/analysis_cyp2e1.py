"""Export the CYP2E1 necrosis response over position and against its protein."""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib as mpl
import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.axes import Axes
from matplotlib.colors import ListedColormap, Normalize
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator

from research.spt.conditions import pattern_idx2name, pattern_name
from research.spt.fields import LABELS, POSITION, SPT_LAYERS, display_factor
from research.spt.plot_data import PlotSource
from research.spt.plot_render import RenderOptions, figure, save_figure
from research.spt.plot_style import PATTERN_COLORMAPS, simulation_color

CYP2E1_PATTERN = "cyp2e1"
CYP2E1_PATTERN_KEY = next(
    key for key, name in pattern_idx2name.items() if name == CYP2E1_PATTERN
)
NECROSIS_FIELD = "rr_necrosis"
PROTEIN_FIELD = "rr_protein"
POSITION_LABEL = "Lobular position (0 periportal, 1 perivenous)"
IDENTITY_COLUMNS = (
    "run",
    "pattern",
    "pattern_name",
    "dose",
    "boundary_flow",
    "time",
    "position",
    "bin_left",
    "bin_right",
)


def _cyp2e1_sources(sources: list[PlotSource]) -> list[PlotSource]:
    """Select the measured-profile cohort by name, never by run identifier."""
    return [
        source
        for source in sources
        if source.run.condition is not None
        and pattern_name(source.run.condition.pattern_key) == CYP2E1_PATTERN
    ]


def _field_frame(profiles: xr.Dataset, field: str, prefix: str) -> pd.DataFrame:
    """Flatten one field of a profile selection into tidy rows, ordered by time."""
    frame = (
        profiles.sel(field=field)
        .to_dataframe()
        .reset_index()
        .sort_values(["run", "time", "position"], kind="stable", ignore_index=True)
    )
    return frame.rename(
        columns={
            name: f"{prefix}_{name}"
            for name in ("mean", "std", "minimum", "maximum")
            if name in frame
        }
    )


def cyp2e1_frames(
    profiles: xr.Dataset, sources: list[PlotSource]
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return necrosis over position and necrosis paired with protein, at the last time.

    Both quantities are read at the same, final spatial time. Per-cell protein does
    not change, but the mesh deforms, so cells cross position bins and the binned
    protein profile of the first time is not the one of the last.
    """
    return _frames(profiles.isel(time=[-1]), sources)


def cyp2e1_timecourse_frames(
    profiles: xr.Dataset, sources: list[PlotSource]
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return the same two frames at every time of the given profiles.

    Fed with the matched-time profiles, the rows at the time `cyp2e1_frames` reads
    are its rows, because both come from this one builder. With the default spatial
    times both end at 86,400 s; a custom spatial end moves only the 24 h tables.
    """
    return _frames(profiles, sources)


def _frames(
    profiles: xr.Dataset, sources: list[PlotSource]
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Flatten necrosis and protein of the CYP2E1 runs at every time in `profiles`."""
    selected = _cyp2e1_sources(sources)
    stored = {str(field) for field in profiles.field.values}
    if not selected or not {NECROSIS_FIELD, PROTEIN_FIELD} <= stored:
        return pd.DataFrame(), pd.DataFrame()
    conditions = {
        source.run.run_id: source.run.condition
        for source in selected
        if source.run.condition is not None
    }
    chosen = profiles.sel(run=list(conditions))
    necrosis = _field_frame(chosen, NECROSIS_FIELD, "necrosis")
    protein = _field_frame(chosen, PROTEIN_FIELD, "protein")
    necrosis["pattern"] = necrosis.run.map(
        {run: condition.pattern_key for run, condition in conditions.items()}
    )
    necrosis["pattern_name"] = necrosis.pattern.map(pattern_name)
    necrosis["dose"] = necrosis.run.map(
        {run: condition.boundary_flow_key + 1 for run, condition in conditions.items()}
    )
    necrosis["boundary_flow"] = necrosis.run.map(
        {run: condition.boundary_flow for run, condition in conditions.items()}
    )
    paired = necrosis.merge(
        protein[["run", "time", "position", "protein_mean", "protein_std"]],
        on=["run", "time", "position"],
        validate="one_to_one",
    )
    return (
        necrosis[
            [
                *IDENTITY_COLUMNS,
                "necrosis_mean",
                "necrosis_std",
                "necrosis_minimum",
                "necrosis_maximum",
                "cell_count",
                "volume",
            ]
        ],
        paired[
            [
                *IDENTITY_COLUMNS,
                "protein_mean",
                "protein_std",
                "necrosis_mean",
                "necrosis_std",
            ]
        ],
    )


def render_cyp2e1_figures(
    necrosis: pd.DataFrame,
    paired: pd.DataFrame,
    directory: Path,
    options: RenderOptions,
) -> list[Path]:
    """Draw necrosis over position and necrosis against protein, one line per flux."""
    if necrosis.empty or paired.empty:
        return []
    written: list[Path] = []
    hours = float(necrosis["time"].iloc[0]) / 3600
    scale = display_factor(NECROSIS_FIELD)
    panels = (
        ("cyp2e1-necrosis-position", necrosis, "position", POSITION_LABEL, 1.0),
        (
            "cyp2e1-necrosis-protein",
            paired,
            "protein_mean",
            f"CYP2E1 {LABELS[PROTEIN_FIELD]}",
            display_factor(PROTEIN_FIELD),
        ),
    )
    # Vector text keeps the flux labels searchable in the published SVG, exactly as
    # the other analysis figures are written.
    with mpl.rc_context({"svg.fonttype": "none", "pdf.fonttype": 42}):
        for name, frame, x_column, x_label, x_scale in panels:
            art = figure((6.4, 3.6))
            try:
                axis = art.add_subplot()
                for dose in sorted(frame["dose"].astype(int).unique().tolist()):
                    ordered = frame[frame["dose"] == dose].sort_values("position")
                    pattern = int(ordered["pattern"].astype(int).iloc[0])
                    axis.plot(
                        ordered[x_column] * x_scale,
                        ordered["necrosis_mean"] * scale,
                        color=simulation_color(pattern, dose),
                        marker="o",
                        markersize=3,
                        label=f"D{dose}",
                    )
                axis.set_xlabel(x_label)
                axis.set_ylabel(LABELS[NECROSIS_FIELD])
                axis.set_ylim(-0.02 * scale, 1.02 * scale)
                # The curves reach the top of the axes at every flux that causes
                # necrosis, so an inset legend would cover them.
                axis.legend(
                    title="Substrate flux",
                    fontsize="small",
                    title_fontsize="small",
                    loc="center left",
                    bbox_to_anchor=(1.02, 0.5),
                    borderaxespad=0.0,
                )
                art.suptitle(f"CYP2E1 necrosis at {hours:g} h")
                save_figure(art, directory / f"{name}.svg", options)
            finally:
                art.clear()
            written.extend(
                directory / f"{name}.{extension}" for extension in options.formats
            )
    return written


def cyp2e1_cell_frame(
    cells: list[xr.Dataset], sources: list[PlotSource]
) -> pd.DataFrame:
    """Return one row per mesh cell of the CYP2E1 cohort, at the last stored time.

    This keeps the solver's own cells. The binned profiles beside it summarize the
    same state, so a reader who needs the unreduced scatter reads this file.
    """
    selected = [
        (dataset, source)
        for dataset, source in zip(cells, sources, strict=True)
        if source.run.condition is not None
        and pattern_name(source.run.condition.pattern_key) == CYP2E1_PATTERN
    ]
    required = {POSITION, PROTEIN_FIELD, NECROSIS_FIELD}
    if not selected or any(
        not required <= set(map(str, dataset.data_vars)) for dataset, _ in selected
    ):
        return pd.DataFrame()
    frames = []
    for dataset, source in selected:
        condition = source.run.condition
        if condition is None:
            continue
        time = float(dataset.time.values[-1])
        at_time = dataset.sel(time=time)
        frame = pd.DataFrame(
            {
                "run": source.run.run_id,
                "pattern": condition.pattern_key,
                "pattern_name": pattern_name(condition.pattern_key),
                "dose": condition.boundary_flow_key + 1,
                "boundary_flow": condition.boundary_flow,
                "time": time,
                "cell": at_time.cell.values,
                "position": at_time[POSITION].values,
                "protein": at_time[PROTEIN_FIELD].values,
                "necrosis": at_time[NECROSIS_FIELD].values,
            }
        )
        frames.append(frame)
    return pd.concat(frames, ignore_index=True)


def render_cyp2e1_cells(
    frame: pd.DataFrame, directory: Path, options: RenderOptions
) -> list[Path]:
    """Draw the unreduced cells: necrosis against protein and against position."""
    if frame.empty:
        return []
    scale = display_factor(NECROSIS_FIELD)
    hours = float(frame["time"].iloc[0]) / 3600
    with mpl.rc_context({"svg.fonttype": "none", "pdf.fonttype": 42}):
        art = figure((9.6, 3.8))
        try:
            axes = art.subplots(1, 2, sharey=True)
            panels = (
                (axes[0], "protein", f"CYP2E1 {LABELS[PROTEIN_FIELD]}"),
                (axes[1], "position", POSITION_LABEL),
            )
            for axis, column, label in panels:
                for dose in sorted(frame["dose"].astype(int).unique().tolist()):
                    block = frame[frame["dose"] == dose]
                    pattern = int(block["pattern"].astype(int).iloc[0])
                    axis.scatter(
                        block[column],
                        block["necrosis"] * scale,
                        s=2,
                        alpha=0.35,
                        linewidths=0,
                        color=simulation_color(pattern, dose),
                        label=f"D{dose}",
                    )
                axis.set_xlabel(label)
            axes[0].set_ylabel(LABELS[NECROSIS_FIELD])
            axes[0].set_ylim(-0.02 * scale, 1.02 * scale)
            handles, labels = axes[0].get_legend_handles_labels()
            legend = axes[1].legend(
                handles,
                labels,
                title="Substrate flux",
                fontsize="small",
                title_fontsize="small",
                loc="center left",
                bbox_to_anchor=(1.02, 0.5),
                borderaxespad=0.0,
                markerscale=4,
            )
            # The cells are drawn translucent so dense regions stay readable; the
            # legend must still show each flux in its own full-strength shade.
            for handle in legend.legend_handles:
                handle.set_alpha(1.0)
            art.suptitle(f"CYP2E1 mesh cells at {hours:g} h")
            save_figure(art, directory / "cyp2e1-necrosis-cells.svg", options)
        finally:
            art.clear()
    return [directory / f"cyp2e1-necrosis-cells.{suffix}" for suffix in options.formats]


TIME_LABEL = "Time [h]"
# The palette's light end is near white, so lines start a quarter of the way in
# to stay visible against the axes.
PROTEIN_COLORMAP = ListedColormap(
    mpl.colormaps[PATTERN_COLORMAPS[CYP2E1_PATTERN_KEY]](np.linspace(0.25, 1.0, 256))
)
NECROSIS_COLORMAP = next(
    layer.colormap for layer in SPT_LAYERS if layer.sid == NECROSIS_FIELD
)


def _flux_figure(count: int) -> Figure:
    """Size a figure for one panel per substrate flux, at most four per row."""
    return figure((3.0 * min(4, count) + 1.2, 2.6 * math.ceil(count / 4)))


def _flux_panels(art: Figure, count: int, y_label: str) -> list[Axes]:
    """Lay out one panel per substrate flux, labelling the outer edges only.

    A panel above a removed spare is the lowest of its column, so it carries the
    time axis label too.
    """
    columns = min(4, count)
    rows = math.ceil(count / columns)
    grid = art.subplots(rows, columns, sharex=True, sharey=True, squeeze=False)
    panels = list(grid.flat)
    for spare in panels[count:]:
        spare.remove()
    # Hours divide into quarters of a day, so ticks fall on 0, 6, 12, 18 and 24 h.
    panels[0].xaxis.set_major_locator(MaxNLocator(nbins=5, steps=[1, 2, 3, 6, 10]))
    for index, axis in enumerate(panels[:count]):
        if index + columns >= count:
            axis.set_xlabel(TIME_LABEL)
            axis.xaxis.set_tick_params(labelbottom=True)
        if index % columns == 0:
            axis.set_ylabel(y_label)
    return panels[:count]


def render_cyp2e1_timecourses(
    necrosis: pd.DataFrame,
    paired: pd.DataFrame,
    directory: Path,
    options: RenderOptions,
) -> list[Path]:
    """Draw necrosis over time and position, one panel per substrate flux.

    The heatmap shows the whole position by time field; the line figure follows each
    position bin over time, colored by the CYP2E1 protein level of that bin.
    """
    if necrosis.empty or paired.empty:
        return []
    scale = display_factor(NECROSIS_FIELD)
    doses = sorted(necrosis["dose"].astype(int).unique().tolist())
    protein_scale = display_factor(PROTEIN_FIELD)
    protein_norm = Normalize(
        float(paired["protein_mean"].min()) * protein_scale,
        float(paired["protein_mean"].max()) * protein_scale,
    )
    written: list[Path] = []
    with mpl.rc_context({"svg.fonttype": "none", "pdf.fonttype": 42}):
        name = "cyp2e1-necrosis-position-timecourse"
        art = _flux_figure(len(doses))
        try:
            panels = _flux_panels(art, len(doses), "Lobular position")
            mesh = None
            for axis, dose in zip(panels, doses, strict=True):
                grid = necrosis[necrosis["dose"] == dose].pivot(
                    index="position", columns="time", values="necrosis_mean"
                )
                mesh = axis.pcolormesh(
                    grid.columns.to_numpy(dtype=float) / 3600,
                    grid.index.to_numpy(dtype=float),
                    np.ma.masked_invalid(grid.to_numpy(dtype=float) * scale),
                    shading="nearest",
                    cmap=NECROSIS_COLORMAP,
                    vmin=0.0,
                    vmax=scale,
                )
                axis.set_title(f"D{dose}")
                # Zero necrosis is drawn white, so an empty bin, which is masked,
                # shows this hatched background instead of passing as alive.
                axis.patch.set_hatch("///")
                axis.patch.set_edgecolor("0.7")
            assert mesh is not None
            art.colorbar(mesh, ax=panels, label=LABELS[NECROSIS_FIELD])
            art.suptitle(
                "CYP2E1 necrosis over time and position (0 periportal, 1 perivenous)"
            )
            save_figure(art, directory / f"{name}.svg", options)
        finally:
            art.clear()
        written.extend(directory / f"{name}.{suffix}" for suffix in options.formats)

        name = "cyp2e1-necrosis-timecourse"
        art = _flux_figure(len(doses))
        try:
            panels = _flux_panels(art, len(doses), LABELS[NECROSIS_FIELD])
            for axis, dose in zip(panels, doses, strict=True):
                block = paired[paired["dose"] == dose]
                for _, ordered in block.sort_values("time").groupby(
                    "position", sort=True
                ):
                    if ordered["necrosis_mean"].isna().all():
                        continue
                    # A bin's protein drifts a little as cells cross bins; its mean
                    # over the run names the bin's CYP2E1 level.
                    level = float(ordered["protein_mean"].mean()) * protein_scale
                    axis.plot(
                        ordered["time"] / 3600,
                        ordered["necrosis_mean"] * scale,
                        color=PROTEIN_COLORMAP(protein_norm(level)),
                        linewidth=1.0,
                    )
                axis.set_title(f"D{dose}")
                axis.set_ylim(-0.02 * scale, 1.02 * scale)
            panels[0].set_xlim(
                float(paired["time"].min()) / 3600, float(paired["time"].max()) / 3600
            )
            art.colorbar(
                mpl.cm.ScalarMappable(norm=protein_norm, cmap=PROTEIN_COLORMAP),
                ax=panels,
                label=f"CYP2E1 {LABELS[PROTEIN_FIELD]}",
            )
            art.suptitle("CYP2E1 necrosis over time, one line per position bin")
            save_figure(art, directory / f"{name}.svg", options)
        finally:
            art.clear()
        written.extend(directory / f"{name}.{suffix}" for suffix in options.formats)
    return written
