"""Unit tests for gsi_ozone.py, using a synthetic gsistat file written with the
statsoz.f90 formats (850, 100, 1102, 1109, 1115), followed by a statsco block
with the same header that must be ignored
"""

from datetime import datetime

import pytest

from score_hv import hv_registry
from score_hv.harvester_base import harvest


def level_row(i, nulev, nusis, count, icerr, svar, obs, omg, pen, rms, std):
    """format 1102: (1x,i4,i4,1x,a20,2i7,1x,f8.3,1x,6(e11.4,1x))"""
    values = (obs, obs - omg, omg, pen, rms, std)
    return (f' {i:4d}{nulev:4d} {nusis:20s}{count:7d}{icerr:7d} {svar:8.3f} '
            + ''.join(f'{v:11.4E} ' for v in values) + '\n')


def summary_row(jiter, dplat, dtype, nread, nkeep, nassim, pen, cpen, qcpen,
                qcfail):
    """format 1115"""
    return (f'o-g {jiter:02d} oz {dplat:11s} {dtype:10s} {nread:9d} '
            f'{nkeep:9d} {nassim:9d} {pen:12.5G} {cpen:12.5G} {qcpen:12.5G} '
            f'{qcfail:8d}\n')


def gsistat():
    lines = []
    for jiter in (1, 3):
        lines += [
            f'OUTER ITERATION jiter={jiter:5d}\n',
            f'ozone total   penalty_all= {300. / jiter:25.18G}\n',
            f'ozone total qcpenalty_all= {290. / jiter:25.18G}\n',
            level_row(1, 0, 'omi_aura', 5000, 7, 6.0, 280., 2. / jiter,
                      1.1, 5., 4.),
            level_row(2, 1, 'ompslp_npp', 100, 0, 0.12, 0.5, -0.01 * jiter,
                      0.9, 0.05, 0.04),
            level_row(3, 2, 'ompslp_npp', 120, 1, -0.15, 1.5, 0.02, 0.0,
                      0.06, 0.05),
            '    it     sat        inst       # read    # keep   # assim  '
            'penalty       cpen      qcpen       qcfail\n',
            summary_row(jiter, 'aura', 'omi', 9000, 5000, 5000, 280.,
                        0.056, 270., 3),
            summary_row(jiter, 'npp', 'ompslp', 300, 220, 100, 20., 0.2,
                        19., 0),
        ]
    lines += [ # statsco (fort.216) uses the same header; not ozone
        'OUTER ITERATION jiter=    1\n',
        level_row(1, 1, 'mopitt', 10, 0, 1.0, 1., 0., 0., 0., 0.),
    ]
    return lines


@pytest.fixture
def gsistat_file(tmp_path):
    path = tmp_path / 'gsistats.2020010106_control'
    path.write_text(''.join(gsistat()))
    return str(path)


def harvest_dict(gsistat_file, **kwargs):
    config = {'harvester_name': hv_registry.GSI_OZONE,
              'filename': gsistat_file}
    config.update(kwargs)
    return {(d.record, d.sensor, d.level, d.iteration, d.statistic): d
            for d in harvest(config)}


def test_level_rows_by_outer_loop(gsistat_file):
    data = harvest_dict(gsistat_file)

    omb = data[('level', 'omi_aura', 0, 1, 'bias')]
    assert omb.datetime == datetime(2020, 1, 1, 6)
    assert omb.ensemble_member == 'control'
    assert omb.usage == 'asm'
    assert omb.value == pytest.approx(2.)
    assert data[('level', 'omi_aura', 0, 3, 'bias')].value == pytest.approx(
        2. / 3, rel=1e-3)
    assert data[('level', 'omi_aura', 0, 1, 'ges_mean')].value == \
        pytest.approx(278.)
    assert data[('level', 'omi_aura', 0, 1, 'count')].value == 5000
    assert data[('level', 'omi_aura', 0, 1, 'n_gross_fail')].value == 7
    assert data[('level', 'ompslp_npp', 1, 3, 'bias')].value == \
        pytest.approx(-0.03)


def test_monitored_levels(gsistat_file):
    data = harvest_dict(gsistat_file)

    monitored = data[('level', 'ompslp_npp', 2, 1, 'obs_error')]
    assert monitored.usage == 'mon'
    assert monitored.value == pytest.approx(0.15)


def test_summary_and_total_rows(gsistat_file):
    data = harvest_dict(gsistat_file)

    assert data[('summary', 'omi_aura', None, 3, 'nassim')].value == 5000
    assert data[('summary', 'ompslp_npp', None, 1, 'nread')].value == 300
    assert data[('summary', 'omi_aura', None, 1, 'n_nonlinqc_fail')].value \
        == 3
    assert data[('total', None, None, 3, 'penalty')].value == \
        pytest.approx(100.)


def test_statsco_block_is_ignored(gsistat_file):
    data = harvest_dict(gsistat_file)

    assert 'mopitt' not in {key[1] for key in data}


def test_filters(gsistat_file):
    data = harvest_dict(gsistat_file, records=['level'], sensors=['omi_aura'],
                        statistics=['bias', 'rms'])

    assert set(data) == {('level', 'omi_aura', 0, j, s)
                         for j in (1, 3) for s in ('bias', 'rms')}


def test_invalid_record(gsistat_file):
    with pytest.raises(KeyError):
        harvest_dict(gsistat_file, records=['radiance'])
