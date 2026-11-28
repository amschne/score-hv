"""Unit tests for gsi_obs_summary.py, using a synthetic gsistat file written
with the statsconv.f90 formats (925, 920, 950, 951)
"""

import math
from datetime import datetime

import pytest

from score_hv import hv_registry
from score_hv.harvester_base import harvest


def fail_line(label, gross, nonlin): # format 925
    return (f' number of {label:>7s} obs that failed gross test = {gross:>6}'
            f' nonlin qc test = {nonlin:>6}\n')


def counts_line(obs_type, jiter, nread, nkeep, num): # format 950
    return (f' type {obs_type:<7s} jiter {jiter:3d} nread {nread:9d} nkeep '
            f'{nkeep:>7} num {num:>7}\n')


def penalty_line(obs_type, pen, qcpen, r, qcr): # format 951
    return (f' type {obs_type:<7s} pen= {pen:25.18E} qcpen= {qcpen:25.18E}'
            f' r= {r:13.6G} qcr= {qcr:13.6G}\n')


def gsistat():
    lines = []
    for jiter in (1, 3): # fort.201: surface pressure
        lines += [' current fit of surface pressure data, ranges in mb\n',
                  ' o-g 01 ps      asm 120 0000      1000  0.100E+00 \n',
                  fail_line('psfc', 5, 1),
                  counts_line('psfc', jiter, 2000, 1500, 1000),
                  penalty_line('psfc', 900. / jiter, 850., 0.9, 0.85)]
    for jiter in (1, 3): # fort.202: winds
        lines += [fail_line('wind', 7, 2),
                  ' number of     u obs =   10 pen= 1.0 cpen= 0.1\n',
                  counts_line('uv', jiter, 3000, 2500, 4000),
                  penalty_line('uv', 4000., 3900., 1.0, 0.98),
                  counts_line('spd', jiter, 0, 0, 0),
                  penalty_line('spd', 0., 0., 0., 0.)]
    for jiter in (1, 3): # fort.212: gps, with an overflowed nkeep field
        lines += [fail_line('gps', 11, 3),
                  ' number of gps obs failed stats qc in NH =     21\n',
                  ' number of gps obs failed stats qc in SH =     22\n',
                  ' number of gps obs failed stats qc in TR =     23\n',
                  counts_line('gps_bnd', jiter, 99999999, '*******', 500000),
                  penalty_line('gps_bnd', 5e5, 4.9e5, 1.0, 0.98)]
    for jiter in (1, 3): # fort.214: synthetic tc mslp, labeled 'psfc'
        lines += [' o-g 01 tcp     asm 112 0000         2  0.100E+00 \n',
                  fail_line('psfc', 0, 0),
                  counts_line('psfc', jiter, 4, 2, 2),
                  penalty_line('psfc', 2., 2., 1.0, 1.0)]
    return lines


@pytest.fixture
def gsistat_file(tmp_path):
    path = tmp_path / 'gsistats.2020010106_control'
    path.write_text(''.join(gsistat()))
    return str(path)


def harvest_dict(gsistat_file, **kwargs):
    config = {'harvester_name': hv_registry.GSI_OBS_SUMMARY,
              'filename': gsistat_file}
    config.update(kwargs)
    return {(d.obs_type, d.iteration, d.statistic): d
            for d in harvest(config)}


def test_counts_penalties_and_failures_by_outer_loop(gsistat_file):
    data = harvest_dict(gsistat_file)

    ps = data[('psfc', 1, 'nassim')]
    assert ps.datetime == datetime(2020, 1, 1, 6)
    assert ps.ensemble_member == 'control'
    assert ps.value == 1000
    assert data[('psfc', 1, 'penalty')].value == pytest.approx(900.)
    assert data[('psfc', 3, 'penalty')].value == pytest.approx(300.)
    assert data[('psfc', 3, 'n_gross_fail')].value == 5
    assert data[('psfc', 3, 'n_nonlinqc_fail')].value == 1

    # the 925 'wind' line belongs to uv, not spd
    assert data[('uv', 1, 'n_gross_fail')].value == 7
    assert ('spd', 1, 'n_gross_fail') not in data
    assert data[('spd', 1, 'nread')].value == 0

    assert data[('gps_bnd', 3, 'n_statsqc_fail_tr')].value == 23
    assert data[('gps_bnd', 1, 'nread')].value == 99999999
    assert math.isnan(data[('gps_bnd', 1, 'nkeep')].value)


def test_tcp_is_not_reported_as_surface_pressure(gsistat_file):
    data = harvest_dict(gsistat_file)

    assert data[('psfc', 1, 'nread')].value == 2000
    assert data[('tcp', 1, 'nread')].value == 4
    assert data[('tcp', 3, 'nassim')].value == 2


def test_tcp_without_preceding_blocks_uses_o_g_rows(tmp_path):
    path = tmp_path / 'gsistats.2020010106_control'
    path.write_text(''.join(gsistat()[-8:])) # only the fort.214 blocks
    data = harvest_dict(str(path))

    assert {key[0] for key in data} == {'tcp'}


def test_obs_type_and_statistic_filters(gsistat_file):
    data = harvest_dict(gsistat_file, obs_types=['tcp', 'gps_bnd'],
                        statistics=['nassim'])

    assert set(data) == {('tcp', 1, 'nassim'), ('tcp', 3, 'nassim'),
                         ('gps_bnd', 1, 'nassim'), ('gps_bnd', 3, 'nassim')}


def test_invalid_statistic(gsistat_file):
    with pytest.raises(KeyError):
        harvest_dict(gsistat_file, statistics=['bias'])
