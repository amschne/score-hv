#!/usr/bin/env python

"""Unit tests for gsi_minimization.py using a synthetic gsistat excerpt in
the pcgsoi.f90 (fort.220) output formats
"""

import pytest

from score_hv import hv_registry
from score_hv.harvester_base import harvest

COST = 'cost,grad,step,b,step? = {:3d} {:3d} {:25.18E} {:25.18E} {:25.18E} {:25.18E} {}'

GSISTAT = '\n'.join([
    'o-g 01 rad   n15          amsua   1000  900  900  1.0 1.0 0.2 0.2',
    COST.format(1, 0, 4.0e5, 2.0e3, 1.0, 0.0, 'good '),
    COST.format(1, 1, 3.0e5, 1.0e3, 1.0, -0.5, 'SMALL'),
    ' PCGSOI: WARNING **** Reset to steepest descent, gnorm(2),gsave,b=  1.0 2.0 3.0',
    COST.format(1, 2, 2.0e5, 5.0e2, 1.0, 0.5, 'good '),
    ' PCGSOI: WARNING **** Stopping inner iteration ***',
    ' gnorm  0.1E-09 less than  0.1E-09',
    COST.format(2, 0, 1.0e5, 1.0e3, 1.0, 0.0, 'good '),
    COST.format(2, 1, 1.2e5, 9.0e2, 1.0, 0.1, 'good '),
    ' PCGSOI: WARNING **** Stopping inner iteration ***',
    ' Penalty increase or constant   2    1  0.12E+01  0.10E+01',
    ' Stepsize calculation terminates inner iteration - probable error',
]) + '\n'


@pytest.fixture
def gsistat_file(tmp_path):
    path = tmp_path / 'gsistats.2023010306_control'
    path.write_text(GSISTAT)
    return str(path)


def test_gsi_minimization_by_outer_loop(gsistat_file):
    data = harvest({'harvester_name': hv_registry.GSI_MINIMIZATION,
                    'filename': gsistat_file})
    stats = {(row.outer_loop, row.statistic): row.value for row in data}
    assert {row.ensemble_member for row in data} == {'control'}
    assert {row.datetime.strftime('%Y%m%d%H') for row in data} == {'2023010306'}

    assert stats[(1, 'initial_cost')] == 4.0e5
    assert stats[(1, 'final_cost')] == 2.0e5
    assert stats[(1, 'cost_reduction')] == 0.5
    assert stats[(1, 'gradient_reduction')] == 0.25
    assert stats[(1, 'inner_iterations')] == 2
    assert stats[(1, 'small_steps')] == 1
    assert stats[(1, 'steepest_descent_resets')] == 1
    assert stats[(1, 'penalty_increase')] == 0
    assert stats[(1, 'probable_error')] == 0

    assert stats[(2, 'cost_reduction')] == pytest.approx(1.2)
    assert stats[(2, 'penalty_increase')] == 1
    assert stats[(2, 'probable_error')] == 1


def test_gsi_minimization_selected_statistics(gsistat_file):
    data = harvest({'harvester_name': hv_registry.GSI_MINIMIZATION,
                    'filename': gsistat_file,
                    'statistics': ['probable_error']})
    assert [(row.outer_loop, row.value) for row in data] == [(1, 0), (2, 1)]
    with pytest.raises(KeyError):
        harvest({'harvester_name': hv_registry.GSI_MINIMIZATION,
                 'filename': gsistat_file, 'statistics': ['jo']})
