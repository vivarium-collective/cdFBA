from dataclasses import dataclass, field
from bigraph_schema.schema import Node, Map, List, Float
from bigraph_schema.methods import apply
from cdFBA.processes import register_processes
from plum import dispatch

#====================
#Volumetric Dataclass
#====================
@dataclass(kw_only=True)
class Volumetric(Node):
    concentrations: Map = field(default_factory= lambda: Map(_value=Float()))
    counts: Map = field(default_factory= lambda: Map(_value=Float()))
    volume: Float = field(default_factory= Float)

def conditional_apply(schema, current, update, key, path):
    """only applies update if specific key is found in the update"""
    if key in update:
        if isinstance(schema, Node):
            subschema = getattr(schema, key)
        else:
            subschema = schema[key]
        applied, merges = apply(
            subschema,
            current[key],
            update[key],
            path + (key, ),
        )
    else:
        applied = current[key]
        merges = []

    return applied, merges

def _check_volume(volume, path):
    if volume is None or volume <= 0:
        raise ValueError(f"Volumetric volume must be positive at {path}, got {volume}")


def _sync_derived(source, derived, source_update, volume, to_concentration, full):
    """Clamp `source` values at zero and refresh `derived` from them.

    `to_concentration` selects the direction: counts -> concentrations divides
    by `volume`, concentrations -> counts multiplies by it.

    When `full` is False, only the keys named in `source_update` are touched, so
    a single-species update costs O(1) instead of O(number of species). The full
    rebuild is used whenever the key sets could differ (structural `_add`,
    `_remove` or `_divide` updates, or maps that are already out of sync).
    """
    if full:
        derived = {}
        keys = list(source)
    else:
        keys = source_update

    if to_concentration:
        for key in keys:
            if key in source:
                value = source[key]
                if value < 0:
                    source[key] = value = 0.0
                derived[key] = value / volume
    else:
        for key in keys:
            if key in source:
                value = source[key]
                if value < 0:
                    source[key] = value = 0.0
                derived[key] = value * volume
    return derived


_STRUCTURAL_KEYS = ('_add', '_remove', '_divide')


def _needs_full_sync(source, derived, source_update):
    if len(source) != len(derived):
        return True
    return any(key in source_update for key in _STRUCTURAL_KEYS)


def volumetric_update(schema, current, update, path):
    """applies update to a volumetric type

    Counts and concentrations are clamped at zero, and the volume must stay
    positive (a ValueError is raised otherwise).
    """
    if not "concentrations" in update:
        updated_counts, merges_counts = conditional_apply(schema, current, update, 'counts', path)
        updated_volume, merges_volume = conditional_apply(schema, current, update, 'volume', path)
        _check_volume(updated_volume, path)
        merges = merges_volume + merges_counts

        counts_update = update.get('counts') or {}
        volume_changed = updated_volume != current['volume']
        full = volume_changed or _needs_full_sync(
            updated_counts, current['concentrations'], counts_update)
        updated_concentrations = _sync_derived(
            updated_counts, current['concentrations'], counts_update,
            updated_volume, True, full)

    else:
        if "volume" in update:
            raise ValueError("Cannot apply volume and concentration updates at the same time")
        if "counts" in update:
            raise ValueError("Cannot apply count and concentration updates at the same time")

        updated_volume = current["volume"]
        _check_volume(updated_volume, path)
        updated_concentrations, merges = conditional_apply(schema, current, update, 'concentrations', path)

        concentrations_update = update['concentrations'] or {}
        full = _needs_full_sync(
            updated_concentrations, current['counts'], concentrations_update)
        updated_counts = _sync_derived(
            updated_concentrations, current['counts'], concentrations_update,
            updated_volume, False, full)

    applied = {
        'counts': updated_counts,
        'concentrations': updated_concentrations,
        'volume': updated_volume,
    }

    return applied, merges

@apply.dispatch
def apply(schema: Volumetric, current, update, path):
    return volumetric_update(schema, current, update, path)

# @dispatch
# def resolve(current: Volumetric, update: Map, path=None):


bounds_type = {
    "lower": "maybe[float]",
    "upper": "maybe[float]"
}

chemostat_type = {
    "concentration": "float"
}

dfba_launch_type = {
    "model_file": "string",
    "config": "map",
    "biomass": "float",
    "parent": "string"
}

dfba_changes_type = {
    "gene_knockout": "maybe[list]",
    "reaction_knockout": "maybe[list]",
    "bounds": "map[bounds]",
    "kinetics": "map",
}

threshold_type = {
    "type": "string",  # add or remove
    "substrate": "string",  # substrate or species to monitor
    "range": {
        "upper": "maybe[float]",
        "lower": "maybe[float]",
    },
    "parent": "string",  # bane of parent species
    "name": "string",
    "changes": "dfba_changes",
    "mass": "float"
}


def register_types(core):
    core.register_type("bounds", bounds_type)
    core.register_type("volumetric", Volumetric)
    core.register_type("threshold", threshold_type)
    core.register_type("dfba_changes", dfba_changes_type)

    return register_processes(core)
