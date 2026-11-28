"""Unit tests for gsi_obs_fit_totals.py, using a synthetic gsistat file written
with the dtast.f90 formats (700-804) plus radiance and ozone o-g rows that must
be ignored
"""

import math

import pytest

from score_hv import hv_registry
from score_hv.harvester_base import harvest


def single(jiter, obs, use, typ, styp, count, bias, rms, cpen, qcpen):
    """formats 701 (typed) and 702 ('all')"""
    if typ == 'all':
        head = f' o-g {jiter:02d} {"":7s} {use:3s} all {"":4s}'
    else:
        head = f' o-g {jiter:02d} {obs:7s} {use:3s} {typ:03d} {styp:04d}'
    return (f'{head} {count:9d} ' +
            ' '.join(f'{v:10.3E}' for v in (bias, rms, cpen, qcpen)) + ' \n')


def multi(jiter, obs, use, typ, styp, stat, values):
    """formats 801/802 (typed) and 803/804 ('all'), 12 layers"""
    if typ == 'all':
        head = f' o-g {jiter:02d} {"":7s} {use:3s} all {"":4s}'
    else:
        head = f' o-g {jiter:02d} {obs:7s} {use:3s} {typ:03d} {styp:04d}'
    if stat == 'count':
        cols = ' '.join(f'{int(v):10d}' for v in values)
    else:
        cols = ' '.join(f'{v:10.3E}' for v in values)
    return f'{head} {stat:5s} {cols} \n'


def gsistat():
    lines = []
    for jiter, bias in ((1, 0.2), (3, 0.1)): # fort.213: sst, two subtypes
        lines += [' current fit of conventional sst data, ranges in K\n',
                  ' pressure levels (hPa)=   0.0 2000.0\n',
                  ' o-g it obs     use typ styp     count       bias'
                  '        rms       cpen      qcpen\n',
                  single(jiter, 'sst', 'asm', 181, 0, 100, bias, 0.5, 1.0, 1.0),
                  single(jiter, 'sst', 'asm', 181, 1, 300, 0.0, 1.0, 2.0, 2.0),
                  single(jiter, '', 'asm', 'all', 0, 400, bias / 4,
                         math.sqrt((100 * 0.25 + 300) / 400), 1.75, 1.75),
                  single(jiter, 'sst', 'mon', 182, 0, 50, -0.3, 0.6, 0., 0.),
                  single(jiter, '', 'mon', 'all', 0, 50, -0.3, 0.6, 0., 0.)]
    for jiter in (1, 3): # fort.212: gps, 12 layers, last is total
        lines += [' current fit of gps data in fractional difference\n',
                  ' o-g it obs     use typ styp  pbot  0.120E+04 ...\n']
        for stat, total in (('count', 5000), ('bias', 1e-3 * jiter),
                            ('rms', 0.02), ('cpen', 1.0), ('qcpen', 0.9)):
            values = [total / 2] * 11 + [total]
            lines.append(multi(jiter, 'gps', 'asm', 4, 0, stat, values))
            lines.append(multi(jiter, '', 'asm', 'all', 0, stat, values))
    lines += [ # ignored: radiance and ozone summaries
        'o-g 01 rad amsua_n15  amsua      n15          100   90   80   1.0\n',
        'o-g 01 oz  sbuv2       n19              10     10     10    1.0\n',
    ]
    for jiter in (1, 3): # fort.214: tcp, with an overflowed count
        lines += [' current fit of surface pressure data, ranges in mb\n',
                  single(jiter, 'tcp', 'asm', 112, 0, 2, 0.5, 1.0, 1.0, 1.0)
                  .replace('        2', '*********'),
                  single(jiter, '', 'asm', 'all', 0, 2, 0.5, 1.0, 1.0, 1.0)]
    return lines


@pytest.fixture
def gsistat_file(tmp_path):
    path = tmp_path / 'gsistats.2020010106_control'
    path.write_text(''.join(gsistat()))
    return str(path)


def harvest_dict(gsistat_file, **kwargs):
    config = {'harvester_name': hv_registry.GSI_OBS_FIT_TOTALS,
              'filename': gsistat_file}
    config.update(kwargs)
    return {(d.variable, d.iteration, d.usage, d.type, d.statistic): d
            for d in harvest(config)}


def test_all_rows_by_outer_loop_and_usage(gsistat_file):
    data = harvest_dict(gsistat_file)

    omb = data[('fit_sst_data', 1, 'asm', 'all', 'bias')]
    assert omb.values == [pytest.approx(0.05)]
    assert omb.plevs_top == [0.] and omb.plevs_bot == [2000.]
    assert omb.units == 'K'
    assert data[('fit_sst_data', 3, 'asm', 'all', 'bias')].values == [
        pytest.approx(0.025)]
    assert data[('fit_sst_data', 1, 'mon', 'all', 'count')].values == [50]
    assert data[('fit_sst_data', 1, 'mon', 'all', 'count')].units is None
    assert data[('fit_tcp_data', 3, 'asm', 'all', 'rms')].values == [1.0]


def test_multi_level_rows_use_total_column(gsistat_file):
    data = harvest_dict(gsistat_file)

    assert data[('fit_gps_data', 1, 'asm', 'all', 'count')].values == [5000]
    assert data[('fit_gps_data', 3, 'asm', 'all', 'bias')].values == [
        pytest.approx(3e-3)]


def test_only_all_rows_by_default_and_others_ignored(gsistat_file):
    data = harvest_dict(gsistat_file)

    assert {key[3] for key in data} == {'all'}
    assert {key[0] for key in data} == {'fit_sst_data', 'fit_gps_data',
                                        'fit_tcp_data'}


def test_obs_types_are_aggregated_over_subtypes(gsistat_file):
    data = harvest_dict(gsistat_file, types=[181, 'all'],
                        variables=['fit_sst_data'])

    typed = {key[4]: data[key].values[0] for key in data
             if key[:4] == ('fit_sst_data', 1, 'asm', '181')}
    all_rows = {key[4]: data[key].values[0] for key in data
                if key[:4] == ('fit_sst_data', 1, 'asm', 'all')}
    assert typed == pytest.approx(all_rows, rel=1e-3) # e10.3 precision


def test_overflowed_count_is_nan(gsistat_file):
    data = harvest_dict(gsistat_file, types=['112'])

    assert math.isnan(data[('fit_tcp_data', 1, 'asm', '112', 'count')]
                      .values[0])


def test_invalid_statistic(gsistat_file):
    with pytest.raises(KeyError):
        harvest_dict(gsistat_file, statistics=['nread'])
