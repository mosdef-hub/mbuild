"""mBuild packing module: a wrapper for PACKMOL.

https://m3g.github.io/Packmol.jl/stable/
"""

import logging
import os
import re
import shutil
import sys
import tempfile
from functools import cache
from itertools import zip_longest
from subprocess import DEVNULL, PIPE, Popen

import numpy as np

from mbuild import clone
from mbuild.box import Box
from mbuild.compound import Compound
from mbuild.exceptions import MBuildError

__all__ = ["fill_box", "fill_region", "fill_sphere", "solvate"]

logger = logging.getLogger(__name__)

PACKMOL = shutil.which("packmol")
# The version of PACKMOL required (`fix_orientation` and `free_rotations`;
# PACKMOL.jl, >= 100)
PACKMOL_MIN_VERSION = (100, 4, 0)
PACKMOL_HEADER = """
tolerance {0:.16f}
filetype xyz
output {1}
seed {2}
{3}
{4}
"""

PACKMOL_STRUCTURE = """
structure {0}
    number {1:d}
    {2}
    {3}
end structure
"""

PACKMOL_CONSTRAIN = """
fix_orientation
"""

# Converts density / mass (kg/m^3 / amu) to number density (nm^-3)
DENSITY_TO_NUMBER = 0.60224


def check_packmol_args(custom_args):
    # List of all available packmol_inputs.
    # Only file-level arguments can be passed.
    allowed_args = [
        "maxit",  # int
        "nloop",  # int
        "fbins",  # float
        "discale",  # float
        "movefrac",  # float
        "avoid_overlap",  # On/Off (empty string "" is on)
        "precision",  # float
        "movebadrandom",  # On/off (empty string "" is on)
        "use_short_tol",  # On/off (empty string "" is on)
        "short_tol_dist",  # float
        "short_tol_scale",  # float
        "tolerance",
        "seed",
    ]
    default_args = ["tolerance", "seed"]
    for key in custom_args:
        if key not in allowed_args:
            raise ValueError(
                f"PACKMOL argument {key} is not usable in `packmol_args`. "
                f"Availble arguments that can be set are {allowed_args}."
                "Only file-level arguments can be set with `packmol_args`."
                "See https://m3g.github.io/Packmol.jl/stable/input_files/global_keywords/"
            )
        if key in default_args:
            logger.info(
                f"The PACKMOL argument {key} was passed to `packmol_args`, "
                "but should be set using the corresponding function parameters. "
                "The value passed to the function will be used. "
                "See the function's doc strings for more information."
            )


def fill_box(
    compound,
    n_compounds=None,
    box=None,
    use_pbc=False,
    density=None,
    number_density=None,
    overlap=0.2,
    seed=12345,
    edge=0.2,
    compound_ratio=None,
    aspect_ratio=None,
    fix_orientation=False,
    free_rotations=None,
    temp_file=None,
    packmol_file=None,
    update_port_locations=False,
    packmol_args=None,
    decimals=3,
):
    """Fill a box with an `mbuild.compound` or `Compound` s using PACKMOL.

    `fill_box` takes a single `Compound` or a list of `Compound` s and
    returns a `Compound` that has been filled to specification by PACKMOL.

    When filling a system, two arguments of `n_compounds` , `box` , and
    `density` must be specified.

    If `n_compounds` and `box` are not None, the specified number of
    compounds will be inserted into a box of the specified size.

    If `n_compounds` and `density` are not None, the corresponding box size
    will be calculated internally. In this case, `n_compounds` must be an int
    and not a list of int.

    If `box` and `density` are not None, the corresponding number of
    compounds will be calculated internally.

    For the cases in which `box` is not specified but generated internally,
    the default behavior is to calculate a cubic box. Optionally,
    `aspect_ratio` can be passed to generate a non-cubic box.

    Parameters
    ----------
    compound : mb.Compound or list of mb.Compound
        Compound or list of compounds to fill in box.
    n_compounds : int or list of int
        Number of compounds to be filled in box.
    box : mb.Box
        Box to be filled by compounds.
    use_pbc : bool, default=False
        If True, applies periodic boundary conditions
        when placing molecules.
        `edge` must be zero when use_pbc is True.
    density : float, units :math:`kg/m^3` , default=None
        Target density for the system in macroscale units. If not None, one of
        `n_compounds` or `box` , but not both, must be specified.
    number_density : float, units compounds/:math:`nm^3`, default=None
        Target number density, in compounds per cubic nanometer. If not
        None, one of `n_compounds` or `box`, but not both, must be
        specified. Specify only one of `density` and `number_density`.
    overlap : float, units nm, default=0.2
        Minimum separation between atoms of different molecules.
    seed : int, default=12345
        Random seed to be passed to PACKMOL.
    edge : float, units nm, default=0.2
        Buffer at the edge of the box to not place molecules. This is necessary
        in some systems because PACKMOL does not account for periodic boundary
        conditions in its optimization.
    compound_ratio : list, default=None
        Ratio of number of each compound to be put in box. Only used in the case
        of `density` and `box` having been specified, `n_compounds` not
        specified, and more than one `compound` .
    aspect_ratio : list of float
        If a non-cubic box is desired, the ratio of box lengths in the x, y, and
        z directions.
    fix_orientation : bool or list of bools
        Specify that compounds should not be rotated when filling the box,
        default=False.
    free_rotations : None, str, tuple of str, or list, default=None
        Which rotations of the compounds are free during the packing:

        * ``None`` (the default): all rotations are free, as when this
          parameter is not given (unless `fix_orientation` is True).
        * One or more axes, as ``"z"``, ``"xz"`` or ``("x", "z")``: the
          compounds keep the orientation they have, except for rotations about
          these axes, which are free. For example, with ``"z"``, flat compounds
          lying in the xy plane stay parallel to it, turning only within it.
        * A list with one of the values above per compound, e.g.
          ``["z", None]``.

        Cannot be combined with ``fix_orientation=True`` for the same compound.
        Requires PACKMOL >= 100.4.0.
    temp_file : str, default=None
        File name to write PACKMOL raw output to.
    packmol_file : str, default=None,
        Provide a filepath to save the PACKMOL input file generated.
    update_port_locations : bool, default=False
        After packing, port locations can be updated, but since compounds
        can be rotated, port orientation may be incorrect.
    packmol_args : dict
        Dictionary where the key, value pairs are options and their
        corresponding keyword arguments for PACKMOL. Some PACKMOL options
        do not require a specified keyword. In this case, the value in
        the dictionary should be an empty string e.g. {'movebadrandom':""}
        These commands are placed at the header of the PACKMOL input file
        and therefore applied to all structures. NOTE: The PACKMOL options
        for seed and tolerance are specified by the function parameters
        seed and overlap.
        Other command options can be found in the PACKMOL userguide:
        https://m3g.github.io/Packmol.jl/stable/input_files/global_keywords/
    decimals : int, default 3
        The number of decimals to write atomic coordinates to in xyz file
        when processing molecules packed by packmol. Higher precision, such as
        5 decimals may be necessary with constrained molecules to keep precise
        bond lengths and angles.

    Notes
    -----
    The packmol_args parameter is designed to only accept file-level
    PACKMOL arguments, as opposed to molecule level arguments.

    The allowed arguments include the following:

        "maxit",  # int
        "nloop",  # int
        "fbins",  # float
        "discale",  # float
        "movefrac",  # float
        "avoid_overlap",  # On/Off (empty string "" is on)
        "precision",  # float
        "movebadrandom",  # On/off (empty string "" is on)
        "use_short_tol",  # On/off (empty string "" is on)
        "short_tol_dist",  # float
        "short_tol_scale",  # float

    The following PACKMOL arguments should be specified
    by the mbuild.packing method's parameters:

    "tolerance", "seed"

    See the PACKMOL documentation for detailed explanations of these arguments:
        https://m3g.github.io/Packmol.jl/stable/input_files/global_keywords/

    Returns
    -------
    filled : mb.Compound
    """
    # check that the user has the PACKMOL binary on their PATH
    _check_packmol(PACKMOL)

    if number_density is not None and number_density <= 0:
        raise ValueError("`number_density` must be greater than zero.")
    if density is not None and number_density is not None:
        raise ValueError(
            "Specify only one of `density` and `number_density`."
        )
    density_arg = density if density is not None else number_density
    arg_count = 3 - [n_compounds, box, density_arg].count(None)
    if arg_count != 2:
        raise ValueError(
            "Exactly 2 of `n_compounds`, `box`, and a density "
            "(`density` or `number_density`) must be specified. "
            f"{arg_count} were given."
        )

    compound, n_compounds, orientation = _normalize_compounds(
        compound, n_compounds, fix_orientation, free_rotations
    )

    if box is None:
        if density is not None:
            total_mass = _validate_mass(compound, n_compounds)
            # Conversion from (amu/(kg/m^3))**(1/3) to nm
            L = (total_mass / density) ** (1 / 3) * 1.1841763
        else:
            # Volume (nm^3) = compounds / (compounds/nm^3)
            L = (sum(n_compounds) / number_density) ** (1 / 3)
        if aspect_ratio is None:
            box = Box(lengths=[L, L, L], angles=[90.0, 90.0, 90.0])
        else:
            L *= np.prod(aspect_ratio) ** (-1 / 3)
            box = [val * L for val in aspect_ratio]
    box, my_mins, my_maxs = _validate_box(box)

    if n_compounds is None:
        box_volume = np.prod(np.asarray(box.lengths))
        if density is not None:
            n_compounds = _n_compounds_from_density(
                compound,
                density,
                box_volume,
                compound_ratio,
                _validate_mass(compound, n_compounds),
            )
        else:
            n_compounds = _n_compounds_from_number_density(
                compound,
                number_density,
                box_volume,
                compound_ratio,
            )

    fill_arg, pbc_arg, periodicity = _box_constraint(my_mins, my_maxs, edge, use_pbc)

    structures = [
        (comp, n, fill_arg, orientation_line)
        for comp, n, orientation_line in zip(compound, n_compounds, orientation)
    ]
    filled = _pack(
        structures,
        overlap=overlap,
        seed=seed,
        packmol_args=packmol_args,
        pbc_arg=pbc_arg,
        periodicity=periodicity,
        temp_file=temp_file,
        packmol_file=packmol_file,
        update_port_locations=update_port_locations,
        decimals=decimals,
    )
    filled.box = box
    return filled


def fill_region(
    compound,
    n_compounds,
    region,
    overlap=0.2,
    bounds=None,
    seed=12345,
    edge=0.2,
    fix_orientation=False,
    free_rotations=None,
    temp_file=None,
    packmol_file=None,
    update_port_locations=False,
    packmol_args=None,
):
    """Fill a region of a box with `mbuild.Compound` (s) using PACKMOL.

    Parameters
    ----------
    compound : mb.Compound or list of mb.Compound
        Compound or list of compounds to fill in region.
    n_compounds : int or list of ints
        Number of compounds to be put in region.
    region : mb.Box or list of mb.Box
        Region to be filled by compounds.
    overlap : float, units nm, default=0.2
        Minimum separation between atoms of different molecules.
    seed : int, default=12345
        Random seed to be passed to PACKMOL.
    edge : float, units nm, default=0.2
        Buffer at the edge of the region to not place molecules. This is
        necessary in some systems because PACKMOL does not account for periodic
        boundary conditions in its optimization.
    fix_orientation : bool or list of bools
        Specify that compounds should not be rotated when filling the box,
        default=False.
    free_rotations : None, str, tuple of str, or list, default=None
        Which rotations of the compounds are free during the packing:

        * ``None`` (the default): all rotations are free, as when this
          parameter is not given (unless `fix_orientation` is True).
        * One or more axes, as ``"z"``, ``"xz"`` or ``("x", "z")``: the
          compounds keep the orientation they have, except for rotations about
          these axes, which are free. For example, with ``"z"``, flat compounds
          lying in the xy plane stay parallel to it, turning only within it.
        * A list with one of the values above per compound, e.g.
          ``["z", None]``.

        Cannot be combined with ``fix_orientation=True`` for the same compound.
        Requires PACKMOL >= 100.4.0.
    bounds : list-like of list-likes of floats [[min_x, min_y, min_z, max_x, max_y, max_z], ...], units nm, default=None
        Bounding(s) within box to pack compound(s). To pack within a bounding
        area that is not the full extent of the region, bounds are required.
        Each item of `compound` must have its own bound specified. Use `None`
        to indicate a given compound is not bounded, e.g.
        `[ [0., 0., 1., 2., 2., 2.], None]` to bound only the first element
        of `compound` and not the second.
    temp_file : str, default=None
        File name to write PACKMOL raw output to.
    packmol_file : str, default=None,
        Provide a filepath to save the PACKMOL input file generated.
    update_port_locations : bool, default=False
        After packing, port locations can be updated, but since compounds
        can be rotated, port orientation may be incorrect.
    packmol_args : dict
        Dictionary where the key, value pairs are options and their
        corresponding keyword arguments for PACKMOL. Some PACKMOL options
        do not require a specified keyword. In this case, the value in
        the dictionary should be an empty string e.g. {'movebadrandom':""}
        These commands are placed at the header of the PACKMOL input file
        and therefore applied to all structures. NOTE: The PACKMOL options
        for seed and tolerance are specified by the function parameters
        seed and overlap.
        Other command options can be found in the PACKMOL userguide:
        https://m3g.github.io/Packmol.jl/stable/input_files/global_keywords/

    Notes
    -----
    The packmol_args parameter is designed to only accept file-level
    PACKMOL arguments, as opposed to molecule level arguments.

    The allowed arguments include the following:

        "maxit",  # int
        "nloop",  # int
        "fbins",  # float
        "discale",  # float
        "movefrac",  # float
        "avoid_overlap",  # On/Off (empty string "" is on)
        "precision",  # float
        "movebadrandom",  # On/off (empty string "" is on)
        "use_short_tol",  # On/off (empty string "" is on)
        "short_tol_dist",  # float
        "short_tol_scale",  # float

    The following PACKMOL arguments should be specified
    by the mbuild.packing method's parameters:

    "tolerance", "seed"

    See the PACKMOL documentation for detailed explanations of these arguments:
        https://m3g.github.io/Packmol.jl/stable/input_files/global_keywords/

    Returns
    -------
    filled : mb.Compound

    If using mulitple regions and compounds, the nth value in each list are used
    in order.
    For example, the third compound will be put in the third region using the
    third value in n_compounds.
    """
    # check that the user has the PACKMOL binary on their PATH
    _check_packmol(PACKMOL)
    compound, n_compounds, orientation = _normalize_compounds(
        compound, n_compounds, fix_orientation, free_rotations
    )
    if bounds is not None:
        if not isinstance(bounds, (list)):
            raise TypeError(
                "`bounds` must be a list of one or more bounding boxes "
                "and/or `None` for each item in `compound`."
            )
        if len(bounds) != len(n_compounds):
            raise ValueError(
                "`compound` and `bounds` must be of equal length. Use `None` "
                "for non-bounded items in `compound`."
            )
        for bound in bounds:
            if not isinstance(bound, (Box, list)):
                raise TypeError(
                    "Each bound in `bounds` must be `None`, `Box`, or a "
                    "list of [min_x, min_y, min_z, max_x, max_y, max_z]."
                )

    # See if region is a single region or list
    my_regions = []
    if isinstance(region, Box):  # Cannot iterate over boxes
        my_regions.append(region)
    # if region is a list of boxes or a list of lists of floats append to my_regions, otherwise the list is expected to be a list of floats
    elif isinstance(region, list):
        for reg in region:
            if isinstance(reg, (list, Box)):
                my_regions.append(reg)
            else:
                raise TypeError(
                    f"list contents expected to be mbuild.Box or list of floats, provided: {type(reg)}"
                )
    else:
        raise TypeError(
            f"expected a list of type: list or mbuild.Box, was provided {region} of type: {type(region)}"
        )
    container = []
    if bounds is None:
        bounds = []
    for bound, reg in zip_longest(bounds, my_regions, fillvalue=None):
        if bound is None:
            container.append(reg)
        else:
            container.append(bound)
    container = [_validate_box(bounding) for bounding in container]

    structures = []
    for comp, m_compounds, orientation_line, (_, reg_min, reg_max) in zip(
        compound, n_compounds, orientation, container
    ):
        fill_arg, _, _ = _box_constraint(reg_min, reg_max, edge, use_pbc=False)
        structures.append((comp, m_compounds, fill_arg, orientation_line))

    return _pack(
        structures,
        overlap=overlap,
        seed=seed,
        packmol_args=packmol_args,
        temp_file=temp_file,
        packmol_file=packmol_file,
        update_port_locations=update_port_locations,
    )


def fill_sphere(
    compound,
    sphere,
    n_compounds=None,
    density=None,
    number_density=None,
    overlap=0.2,
    seed=12345,
    edge=0.2,
    compound_ratio=None,
    fix_orientation=False,
    free_rotations=None,
    temp_file=None,
    packmol_file=None,
    update_port_locations=False,
    packmol_args=None,
):
    """Fill a sphere with a compound using PACKMOL.

    One argument of `n_compounds and density` must be specified.

    If `n_compounds` is not None, the specified number of n_compounds will be
    inserted into a sphere of the specified size.

    If `density` is not None, the corresponding number of compounds will be
    calculated internally.

    Parameters
    ----------
    compound : mb.Compound or list of mb.Compound
        Compound or list of compounds to be put in box.
    sphere : list, units nm
        Sphere coordinates in the form [x_center, y_center, z_center, radius]
    n_compounds : int or list of int
        Number of compounds to be put in box.
    density : float, units :math:`kg/m^3`, default=None
        Target density for the sphere in macroscale units.
    number_density : float, units compounds/:math:`nm^3`, default=None
        Target number density, in compounds per cubic nanometer.
        Specify only one of `density` and `number_density`.
    overlap : float, units nm, default=0.2
        Minimum separation between atoms of different molecules.
    seed : int, default=12345
        Random seed to be passed to PACKMOL.
    edge : float, units nm, default=0.2
        Buffer at the edge of the sphere to not place molecules. This is
        necessary in some systems because PACKMOL does not account for periodic
        boundary conditions in its optimization.
    compound_ratio : list, default=None
        Ratio of number of each compound to be put in sphere. Only used in the
        case of `density` having been specified, `n_compounds` not specified,
        and more than one `compound`.
    fix_orientation : bool or list of bools
        Specify that compounds should not be rotated when filling the sphere,
        default=False.
    free_rotations : None, str, tuple of str, or list, default=None
        Which rotations of the compounds are free during the packing:

        * ``None`` (the default): all rotations are free, as when this
          parameter is not given (unless `fix_orientation` is True).
        * One or more axes, as ``"z"``, ``"xz"`` or ``("x", "z")``: the
          compounds keep the orientation they have, except for rotations about
          these axes, which are free. For example, with ``"z"``, flat compounds
          lying in the xy plane stay parallel to it, turning only within it.
        * A list with one of the values above per compound, e.g.
          ``["z", None]``.

        Cannot be combined with ``fix_orientation=True`` for the same compound.
        Requires PACKMOL >= 100.4.0.
    temp_file : str, default=None
        File name to write PACKMOL raw output to.
    packmol_file : str, default=None,
        Provide a filepath to save the PACKMOL input file generated.
    update_port_locations : bool, default=False
        After packing, port locations can be updated, but since compounds
        can be rotated, port orientation may be incorrect.
    packmol_args : dict
        Dictionary where the key, value pairs are options and their
        corresponding keyword arguments for PACKMOL. Some PACKMOL options
        do not require a specified keyword. In this case, the value in
        the dictionary should be an empty string e.g. {'movebadrandom':""}
        These commands are placed at the header of the PACKMOL input file
        and therefore applied to all structures. NOTE: The PACKMOL options
        for seed and tolerance are specified by the function parameters
        seed and overlap.
        Other command options can be found in the PACKMOL userguide:
        https://m3g.github.io/Packmol.jl/stable/input_files/global_keywords/

    Notes
    -----
    The packmol_args parameter is designed to only accept file-level
    PACKMOL arguments, as opposed to molecule level arguments.

    The allowed arguments include the following:

        "maxit",  # int
        "nloop",  # int
        "fbins",  # float
        "discale",  # float
        "movefrac",  # float
        "avoid_overlap",  # On/Off (empty string "" is on)
        "precision",  # float
        "movebadrandom",  # On/off (empty string "" is on)
        "use_short_tol",  # On/off (empty string "" is on)
        "short_tol_dist",  # float
        "short_tol_scale",  # float

    The following PACKMOL arguments should be specified
    by the mbuild.packing method's parameters:

    "tolerance", "seed"

    See the PACKMOL documentation for detailed explanations of these arguments:
        https://m3g.github.io/Packmol.jl/stable/input_files/global_keywords/

    Returns
    -------
    filled : mb.Compound
    """
    _check_packmol(PACKMOL)

    if number_density is not None and number_density <= 0:
        raise ValueError("`number_density` must be greater than zero.")
    if density is not None and number_density is not None:
        raise ValueError(
            "Specify only one of `density` and `number_density`."
        )
    density_arg = density if density is not None else number_density
    arg_count = 2 - [n_compounds, density_arg].count(None)
    if arg_count != 1:
        raise ValueError(
            "Exactly 1 of `n_compounds` and a density "
            "(`density` or `number_density`) must be specified. "
            f"{arg_count} were given."
        )

    if isinstance(sphere, (list, set, tuple)):
        if len(sphere) != 4:
            raise ValueError("`sphere` must be a list of len 4")
    else:
        raise TypeError("`sphere` must be a list")

    compound, n_compounds, orientation = _normalize_compounds(
        compound, n_compounds, fix_orientation, free_rotations
    )

    for coord in sphere[:3]:
        if coord < sphere[3]:
            raise ValueError("`sphere` center coordinates must be greater than radius.")

    # Apply edge buffer
    radius = sphere[3] - edge

    if n_compounds is None and (
        density is not None or number_density is not None
    ):
        sphere_volume = 4 / 3 * np.pi * radius**3
        if density is not None:
            n_compounds = _n_compounds_from_density(
                compound,
                density,
                sphere_volume,
                compound_ratio,
                _validate_mass(compound, n_compounds),
            )
        else:
            n_compounds = _n_compounds_from_number_density(
                compound,
                number_density,
                sphere_volume,
                compound_ratio,
            )

    # In angstroms for packmol.
    sphere = np.multiply(sphere, 10)
    radius *= 10

    fill_arg = "inside sphere {:.3f} {:.3f} {:.3f} {:.3f}".format(*sphere[:3], radius)
    structures = [
        (comp, n, fill_arg, orientation_line)
        for comp, n, orientation_line in zip(compound, n_compounds, orientation)
    ]
    return _pack(
        structures,
        overlap=overlap,
        seed=seed,
        packmol_args=packmol_args,
        temp_file=temp_file,
        packmol_file=packmol_file,
        update_port_locations=update_port_locations,
    )


def solvate(
    solute,
    solvent,
    n_solvent,
    box,
    use_pbc=False,
    overlap=0.2,
    seed=12345,
    edge=0.2,
    fix_orientation=False,
    free_rotations=None,
    temp_file=None,
    packmol_file=None,
    update_port_locations=False,
    center_solute=True,
    packmol_args=None,
):
    """Solvate a compound in a box of solvent using PACKMOL.

    Parameters
    ----------
    solute : mb.Compound
        Compound to be placed in a box and solvated.
    solvent : mb.Compound
        Compound to solvate the box.
    n_solvent : int
        Number of solvents to be put in box.
    box : mb.Box
        Box to be filled by compounds.
    use_pbc : bool, default=False
        If True, applies periodic boundary conditions
        when placing molecules.
        `edge` must be zero when use_pbc is True.
    overlap : float, units nm, default=0.2
        Minimum separation between atoms of different molecules.
    seed : int, default=12345
        Random seed to be passed to PACKMOL.
    edge : float, units nm, default=0.2
        Buffer at the edge of the box to not place molecules. This is necessary
        in some systems because PACKMOL does not account for periodic boundary
        conditions in its optimization.
    fix_orientation : bool
        Specify if solvent should not be rotated when filling box,
        default=False.
    free_rotations : None, str, tuple of str, or list, default=None
        Which rotations of the solvent molecules are free during the packing:

        * ``None`` (the default): all rotations are free, as when this
          parameter is not given (unless `fix_orientation` is True).
        * One or more axes, as ``"z"``, ``"xz"`` or ``("x", "z")``: the
          solvent molecules keep the orientation they have, except for rotations about
          these axes, which are free. For example, with ``"z"``, flat solvent molecules
          lying in the xy plane stay parallel to it, turning only within it.
        * A list with one of the values above per solvent, e.g.
          ``["z", None]``.

        Cannot be combined with ``fix_orientation=True`` for the same solvent.
        Requires PACKMOL >= 100.4.0.
    temp_file : str, default=None
        File name to write PACKMOL raw output to.
    packmol_file : str, default=None,
        Provide a filepath to save the PACKMOL input file generated.
    update_port_locations : bool, default=False
        After packing, port locations can be updated, but since compounds
        can be rotated, port orientation may be incorrect.
    center_solute : bool, optional, default=True
        Move solute center of mass to the center of the `mb.Box` used.
    packmol_args : dict
        Dictionary where the key, value pairs are options and their
        corresponding keyword arguments for PACKMOL. Some PACKMOL options
        do not require a specified keyword. In this case, the value in
        the dictionary should be an empty string e.g. {'movebadrandom':""}
        These commands are placed at the header of the PACKMOL input file
        and therefore applied to all structures. NOTE: The PACKMOL options
        for seed and tolerance are specified by the function parameters
        seed and overlap.
        Other command options can be found in the PACKMOL userguide:
        https://m3g.github.io/Packmol.jl/stable/input_files/global_keywords/

    Notes
    -----
    The packmol_args parameter is designed to only accept file-level
    PACKMOL arguments, as opposed to molecule level arguments.

    The allowed arguments include the following:

        "maxit",  # int
        "nloop",  # int
        "fbins",  # float
        "discale",  # float
        "movefrac",  # float
        "avoid_overlap",  # On/Off (empty string "" is on)
        "precision",  # float
        "movebadrandom",  # On/off (empty string "" is on)
        "use_short_tol",  # On/off (empty string "" is on)
        "short_tol_dist",  # float
        "short_tol_scale",  # float

    The following PACKMOL arguments should be specified
    by the mbuild.packing method's parameters:

    "tolerance", "seed"

    See the PACKMOL documentation for detailed explanations of these arguments:
        https://m3g.github.io/Packmol.jl/stable/input_files/global_keywords/

    Returns
    -------
    solvated : mb.Compound
    """
    # check that the user has the PACKMOL binary on their PATH
    _check_packmol(PACKMOL)

    (box, min_tmp, max_tmp) = _validate_box(box)
    solvent, n_solvent, orientation = _normalize_compounds(
        solvent, n_solvent, fix_orientation, free_rotations
    )

    fill_arg, pbc_arg, periodicity = _box_constraint(min_tmp, max_tmp, edge, use_pbc)
    # In angstroms for packmol.
    if center_solute:
        center_solute = (np.asarray(max_tmp) * 10 + np.asarray(min_tmp) * 10) / 2
    else:
        center_solute = solute.pos * 10

    solute_arg = "center\n    fixed {:.3f} {:.3f} {:.3f} 0. 0. 0.".format(
        *center_solute.tolist()
    )
    structures = [(solute, 1, solute_arg, "")] + [
        (solv, n, fill_arg, orientation_line)
        for solv, n, orientation_line in zip(solvent, n_solvent, orientation)
    ]
    return _pack(
        structures,
        overlap=overlap,
        seed=seed,
        packmol_args=packmol_args,
        pbc_arg=pbc_arg,
        periodicity=periodicity,
        temp_file=temp_file,
        packmol_file=packmol_file,
        update_port_locations=update_port_locations,
    )


def _box_constraint(mins, maxs, edge, use_pbc):
    """Return the PACKMOL lines that confine molecules to a box.

    Parameters
    ----------
    mins, maxs : list-like of float, units nm
        Box corners.
    edge : float, units nm
        Buffer kept free of molecules inside each box face.
    use_pbc : bool
        Pack with periodic boundaries instead of an `inside box` constraint.

    Returns
    -------
    fill_arg : str
        Per-structure `inside box` line, or empty when `use_pbc` is True.
    pbc_arg : str
        File-level `pbc` line, or empty when `use_pbc` is False.
    periodicity : tuple of bool

    Raises
    ------
    ValueError
        If `use_pbc` is True and `edge` is not 0.
    """
    if use_pbc and edge != 0:
        raise ValueError("edge must be 0 if use_pbc is set to True")
    box_mins = np.asarray(mins) * 10 + edge * 10
    box_maxs = np.asarray(maxs) * 10 - edge * 10
    box_arg = "{:.3f} {:.3f} {:.3f} {:.3f} {:.3f} {:.3f}".format(*box_mins, *box_maxs)
    if use_pbc:
        return "", f"pbc {box_arg}", (True, True, True)
    return f"inside box {box_arg}", "", (False, False, False)


def _pack(
    structures,
    overlap,
    seed,
    packmol_args,
    temp_file,
    packmol_file,
    update_port_locations,
    pbc_arg="",
    periodicity=(False, False, False),
    decimals=3,
):
    """Run PACKMOL on `structures` and return the packed Compound.

    Parameters
    ----------
    structures : list of (mb.Compound, int, str, str)
        For each structure: the compound, the number of copies to pack, its
        PACKMOL placement constraint, and its PACKMOL orientation line.
    overlap : float, units nm
    seed : int
    packmol_args : dict or None
    temp_file : str or None
        File name to copy the raw PACKMOL output to.
    packmol_file : str or None
        File name to save the PACKMOL input file to.
    update_port_locations : bool
    pbc_arg : str, default=""
        PACKMOL `pbc` line, or empty for no periodic boundaries.
    periodicity : tuple of bool, default=(False, False, False)
        Periodicity of the returned Compound.
    decimals : int, default=3
        Decimals of the coordinates written for each structure.

    Returns
    -------
    filled : mb.Compound
        Contains the copies of each structure, in the order given.
    """
    filled_xyz = _new_xyz_file()
    structure_xyz = []
    try:
        input_text = _packmol_header(
            overlap, filled_xyz.name, seed, packmol_args, pbc_arg
        )
        for comp, n, constraint, orientation_line in structures:
            comp_xyz = _new_xyz_file()
            structure_xyz.append(comp_xyz)
            comp.save(comp_xyz.name, decimals=decimals, overwrite=True)
            input_text += PACKMOL_STRUCTURE.format(
                comp_xyz.name, int(n), constraint, orientation_line
            )
        _run_packmol(input_text, filled_xyz, temp_file, packmol_file)

        filled = Compound(periodicity=periodicity)
        filled = _create_topology(
            filled, [s[0] for s in structures], [int(s[1]) for s in structures]
        )
        filled.update_coordinates(
            filled_xyz.name, update_port_locations=update_port_locations
        )
    finally:
        for file_handle in structure_xyz + [filled_xyz]:
            file_handle.close()
            os.unlink(file_handle.name)
    return filled


def _normalize_compounds(compound, n_compounds, fix_orientation, free_rotations):
    """Wrap the per-compound packing arguments in lists and validate them.

    Returns
    -------
    compound : list of mb.Compound
    n_compounds : list of int, or None if `n_compounds` is None
    orientation : list of str
        PACKMOL orientation lines, one per compound.
    """
    if not isinstance(compound, (list, set)):
        compound = [compound]
    if n_compounds is not None and not isinstance(n_compounds, (list, set)):
        n_compounds = [n_compounds]
    if not isinstance(fix_orientation, (list, set)):
        fix_orientation = [fix_orientation] * len(compound)

    if n_compounds is not None and len(compound) != len(n_compounds):
        raise ValueError("`compound` and `n_compounds` must be of equal length.")
    if len(compound) != len(fix_orientation):
        raise ValueError(
            "`compound`, `n_compounds`, and `fix_orientation` must be of equal length."
        )
    orientation = _orientation_lines(fix_orientation, free_rotations, len(compound))
    return compound, n_compounds, orientation


def _n_compounds_from_density(compound, density, volume, compound_ratio, total_mass):
    """Return the number of each compound that fills `volume` at `density`.

    Parameters
    ----------
    compound : list of mb.Compound
    density : float, units kg/m^3
    volume : float, units nm^3
    compound_ratio : list of float or None
        Required when `compound` has more than one item.
    total_mass : float, units amu
        Mass of one of each compound; used when `compound` has one item.

    Returns
    -------
    n_compounds : list of int
    """
    if len(compound) == 1:
        return [int(density / total_mass * volume * DENSITY_TO_NUMBER)]
    if compound_ratio is None:
        raise ValueError(
            "Determining `n_compounds` from `density` for systems with more "
            "than one compound type requires `compound_ratio`."
        )
    if len(compound) != len(compound_ratio):
        raise ValueError("Length of `compound_ratio` must equal length of `compound`")
    prototype_mass = sum(r * c.mass for c, r in zip(compound, compound_ratio))
    n_prototypes = int(density / prototype_mass * volume * DENSITY_TO_NUMBER)
    return [int(n_prototypes * r) for r in compound_ratio]


def _packmol_header(overlap, output, seed, packmol_args, pbc_arg=""):
    """Return the file-level section of a PACKMOL input file.

    Parameters
    ----------
    overlap : float, units nm
    output : str
        Path PACKMOL writes the packed structure to.
    seed : int
    packmol_args : dict or None
        Extra file-level PACKMOL keywords; see `check_packmol_args`.
    pbc_arg : str, default=""
        PACKMOL `pbc` line, or empty for no periodic boundaries.
    """
    packmol_commands = ""
    if packmol_args:
        check_packmol_args(packmol_args)
        for arg, val in packmol_args.items():
            packmol_commands += f"{arg} {val} \n"
    return PACKMOL_HEADER.format(overlap * 10, output, seed, packmol_commands, pbc_arg)


def _orientation_lines(fix_orientation, free_rotations, n):
    """Return the PACKMOL lines of the orientation of each of `n` compounds.

    `fix_orientation` is a list of `n` bools; `free_rotations` is None, the
    axes of all compounds ("z", "xz", ("x", "z")), or a list of `n` of these.
    """
    if not isinstance(free_rotations, list):
        free_rotations = [free_rotations] * n
    if len(free_rotations) != n:
        raise ValueError(
            "`free_rotations` must have one entry per compound, or be given "
            "once for all of them."
        )
    lines = []
    for fixed, axes in zip(fix_orientation, free_rotations):
        if axes is None:
            lines.append(PACKMOL_CONSTRAIN if fixed else "")
            continue
        if fixed:
            raise ValueError(
                "`fix_orientation` and `free_rotations` cannot be both set for "
                "the same compound."
            )
        letters = [c for c in "".join(axes) if c not in " ,"]
        if (
            not letters
            or any(c not in "xyz" for c in letters)
            or len(set(letters)) != len(letters)
        ):
            raise ValueError(
                f"Invalid `free_rotations` value: {axes!r}. Give the free axes, "
                'some of x, y and z (e.g. "z" or "xz"), or None (not the '
                'string "None") for all rotations free.'
            )
        lines.append("free_rotations " + " ".join(letters))
    return lines


def _validate_mass(compound, n_compounds):
    """Check the mass of the compounds passed into the packing functions.

    Raises an error if the total mass is zero, and density cannot be used to
    find box size or number of compounds.
    Returns a warning of any subcompound in compound has a mass of zero.
    """
    if n_compounds is None:
        n_compounds = [1] * len(compound)
    found_zero_mass = False
    total_mass = 0
    for c, n in zip(compound, n_compounds):
        comp_masses = np.array([c._particle_mass(p) for p in c.particles()])
        if 0.0 in comp_masses or None in comp_masses:
            found_zero_mass = True
        comp_masses[comp_masses is None] = 0.0
        total_mass += np.sum(comp_masses) * n

    if total_mass == 0:
        raise MBuildError(
            "The total mass of your compound(s) is zero "
            "In order to use density when packing a box, the mass of "
            "the compounds must be set. See the doc strings of the "
            "Compound() class in compound.py for more information "
            "on how mass is handled."
        )
    if found_zero_mass:
        logger.info(
            "Some of the compounds or subcompounds in `compound` "
            "have a mass of zero/None. This may have an effect on "
            "density calculations"
        )
    return total_mass


def _validate_box(box):
    """Ensure that the box passed by the user can be formatted as an mbuild.Box.

    Parameters
    ----------
    box : mbuild.Box or a tuple or list thereof
        Box or inputs to `mbuild.Box` to generate a `mbuild.Box`.

    Returns
    -------
    box : mbuild.Box
    mins : list-like
    maxs : list-like
    """
    if isinstance(box, (list, tuple)):
        if len(box) == 3:
            mins = [0.0, 0.0, 0.0]
            maxs = box
            box = Box.from_mins_maxs_angles(
                mins=mins, maxs=maxs, angles=(90.0, 90.0, 90.0)
            )
        elif len(box) == 6:
            mins = box[:3]
            maxs = box[3:]
            box = Box.from_mins_maxs_angles(
                mins=mins, maxs=maxs, angles=(90.0, 90.0, 90.0)
            )
        else:
            raise MBuildError(
                "Unknown format for `box` parameter. Must pass a"
                " list/tuple of length 3 (box lengths) or length"
                " 6 (box mins and maxes) or an mbuild.Box object."
            )

    elif isinstance(box, Box):
        mins = [0.0, 0.0, 0.0]
        maxs = box.lengths
    else:
        raise MBuildError(
            "Unknown format for `box` parameter. Must pass a list/tuple of "
            "length 3 (box lengths) or length 6 (box mins and maxes) or an "
            "mbuild.Box object."
        )
    return (box, mins, maxs)


def _new_xyz_file():
    """Generate PDB file using tempfile.NamedTemporaryFile.

    Return
    ------
    _ : file-object
        Temporary PDB file.
    """
    return tempfile.NamedTemporaryFile(suffix=".xyz", delete=False)


def _create_topology(container, comp_to_add, n_compounds):
    """Return updated mBuild compound with new coordinates.

    Parameters
    ----------
    container : mb.Compound, required
        Compound containing the updated system generated by PACKMOL.
    comp_to_add : mb.Compound or list of mb.Compounds, required
        Compound(s) to add to the container.
    container : int or list of int, required
        Amount of comp_to_add to container.

    Return
    ------
    container : mb.Compound
        Compound with added compounds from PACKMOL.
    """
    container_list = []
    for comp, m_compound in zip(comp_to_add, n_compounds):
        for _ in range(m_compound):
            container_list.append(clone(comp))

    container.add(container_list)
    return container


def _packmol_error(out, err):
    """Log packmol output to files."""
    with open("log.txt", "w") as log_file:
        log_file.write(out)
    raise RuntimeError("PACKMOL failed. See 'log.txt'")


def _run_packmol(input_text, filled_xyz, temp_file, packmol_file):
    """Call PACKMOL to pack system based on the input text.

    Parameters
    ----------
    input_text : str, required
        String formatted in the input file syntax for PACKMOL.
    filled_xyz : `tempfile` object, required
        Tempfile that will store the results of PACKMOL packing.
    temp_file : `tempfile` object, required
        Where to copy the filled tempfile.
    packmol_file : str, required
        Path to save the generated PACKMOL input file if desired.
    """
    # Create input file
    with tempfile.NamedTemporaryFile(
        mode="w", delete=False, prefix="packmol-", suffix=".inp"
    ) as packmol_inp:
        packmol_inp.write(input_text)
    # Save PACKMOL file to cwd
    if packmol_file:
        with (
            open(packmol_inp.name, "r") as inp_file,
            open(packmol_file, "w") as new_file,
        ):
            shutil.copyfileobj(inp_file, new_file)

    with open(packmol_inp.name) as inp_file:
        proc = Popen(
            [PACKMOL],
            stdin=inp_file,
            stdout=PIPE,
            stderr=PIPE,
            universal_newlines=True,
        )
        out, err = proc.communicate()

    if "WITHOUT PERFECT PACKING" in out:
        logger.warning(
            "Packmol finished with imperfect packing. Using the .xyz_FORCED "
            "file instead. This may not be a sufficient packing result."
        )
        shutil.copyfile(f"{filled_xyz.name}_FORCED", filled_xyz.name)

    if "ERROR" in out or proc.returncode != 0:
        _packmol_error(out, err)
    else:
        # Delete input file if success
        os.remove(packmol_inp.name)

    if temp_file is not None:
        shutil.copyfile(filled_xyz.name, temp_file)


def _check_packmol(PACKMOL):  # pragma: no cover
    if not PACKMOL:
        msg = "Packmol not found."
        if sys.platform.startswith("win"):
            msg = (
                msg + " If packmol is already installed, make sure that the "
                "packmol.exe is on the path."
            )
        raise OSError(msg)
    version = _packmol_version(PACKMOL)
    if version is None or version < PACKMOL_MIN_VERSION:
        found = "an older version" if version is None else ".".join(map(str, version))
        raise OSError(
            "mBuild requires PACKMOL >= {} (found {}, at {}).".format(
                ".".join(map(str, PACKMOL_MIN_VERSION)), found, PACKMOL
            )
        )


@cache
def _packmol_version(packmol):  # pragma: no cover
    """Return the version of the PACKMOL executable, or None if not found."""
    # stdin is empty: versions without --version (< 100) read the input from it
    proc = Popen(
        [packmol, "--version"],
        stdin=DEVNULL,
        stdout=PIPE,
        stderr=PIPE,
        universal_newlines=True,
    )
    out, _ = proc.communicate(timeout=60)
    return _parse_packmol_version(out)


def _parse_packmol_version(text):
    """Parse the output of `packmol --version` into a tuple of integers."""
    match = re.search(r"packmol (\d+)\.(\d+)\.(\d+)", text)
    if match is None:
        return None
    return tuple(int(v) for v in match.groups())


def _n_compounds_from_number_density(
    compound, number_density, volume, compound_ratio=None
):
    """Return the number of each compound that fills `volume`.

    The compounds fill `volume` at `number_density`.

    Parameters
    ----------
    compound : list of mb.Compound
    number_density : float, units compounds/nm^3
    volume : float, units nm^3
    compound_ratio : list of float or None
        Required when `compound` has more than one item.

    Returns
    -------
    n_compounds : list of int
    """
    if number_density <= 0:
        raise ValueError("`number_density` must be greater than zero.")
    total = number_density * volume
    if len(compound) == 1:
        return [int(total)]
    if compound_ratio is None:
        raise ValueError(
            "Determining `n_compounds` from `number_density` for systems with "
            "more than one compound type requires `compound_ratio`."
        )
    if len(compound) != len(compound_ratio):
        raise ValueError(
            "Length of `compound_ratio` must equal length of `compound`"
        )
    return [
        int(total * ratio / sum(compound_ratio))
        for ratio in compound_ratio
    ]
