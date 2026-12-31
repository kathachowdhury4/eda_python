"""Family D03-F07: 10,000 addressable slots; see configuration status before execution."""
from typing import Any as _EDAAny
from eda import family_grid as grid
from eda.models import MODELS

FAMILY_ID = 'D03-F07'
CONFIGURATION_COUNT = grid.SLOTS

def configuration(slot: '_EDAAny') -> '_EDAAny':
    return grid.configuration(FAMILY_ID, slot)

def solve(slot: '_EDAAny', custom_parameters: '_EDAAny'=None) -> '_EDAAny':
    return grid.solve(FAMILY_ID, slot, custom_parameters)

def validate(slot: '_EDAAny') -> '_EDAAny':
    return grid.validate(FAMILY_ID, slot)

def catalog(offset: 'int'=0, limit: 'int'=20) -> '_EDAAny':
    return grid.page(FAMILY_ID, offset, limit)

def parameter_template(slot: 'int'=1) -> '_EDAAny':
    return grid.parameter_template(FAMILY_ID, slot)


def compact_bundle(bundle_path: '_EDAAny', approved_digest: '_EDAAny') -> '_EDAAny':
    return grid.compact_bundle(FAMILY_ID, bundle_path, approved_digest)


# Explicit, separate research model. The existing exact-model API stays blocked.
def research_configuration(slot: '_EDAAny') -> '_EDAAny':
    from eda.compact_research import configuration
    return configuration(FAMILY_ID, slot)

def research_solve(slot: '_EDAAny', custom_parameters: '_EDAAny'=None) -> '_EDAAny':
    from eda.compact_research import solve
    return solve(FAMILY_ID, slot, custom_parameters)

def research_validate(slot: '_EDAAny') -> '_EDAAny':
    from eda.compact_research import validate
    return validate(FAMILY_ID, slot)

def research_parameter_template() -> '_EDAAny':
    from eda.compact_research import MODELS as research_models
    return research_models[FAMILY_ID].card()
