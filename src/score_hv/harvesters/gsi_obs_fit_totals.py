"""Harvest the total-column observation fit statistics (o-g rows) that the GSI
writes to the gsistat file (dtast.f90) for every conventional obs type and
outer loop (jiter), e.g. for sea surface temperature:

     current fit of conventional sst data, ranges in K
     pressure levels (hPa)=   0.0 2000.0
     o-g it obs     use typ styp     count       bias        rms       cpen      qcpen
     o-g 01 sst     asm 181 0000      1234  0.123E+00  0.456E+00  0.789E+00  0.789E+00
     o-g 01         asm all           1234  0.123E+00  0.456E+00  0.789E+00  0.789E+00

and, for multi-level obs (uv, t, q, gps), rows with a statistic column and 12
pressure layers, the last of which is the total column (0-2000 hPa):

     o-g 01 gps     asm 004 0000 count        12 ...      5678
     o-g 01 gps     asm 004 0000 bias  0.100E-02 ...  0.300E-02

jiter 1 is computed from the background (O-B); jiter miter+1 is computed from
the final analysis (O-A). Only the total column is harvested. The output has
the same shape as the gsi_conventional_obs harvester (single level, 0-2000 hPa)
so it can be stored with the gsi_conventional_obs translator in score-db.

Rows for a specific obs type (e.g. '181') are aggregated over subtypes:
counts are summed, bias, cpen and qcpen are count-weighted means and rms is the
root of the count-weighted mean square.
"""

import math
from collections import namedtuple, defaultdict
from dataclasses import dataclass, field
from datetime import datetime

from score_hv.config_base import ConfigInterface

HARVESTER_NAME = 'gsi_obs_fit_totals'

VALID_STATISTICS = (
    'count', # number of obs
    'bias', # mean obs departure (o-g)
    'rms', # root mean square obs departure
    'cpen', # penalty per ob
    'qcpen', # nonlinear qc penalty per ob
)

USAGES = ('asm', 'rej', 'mon') # assimilated, rejected, monitored

# GSI obs labels (ioctype) are stored as fit_<label>_data, except ps, which
# keeps the gsi_conventional_obs name fit_psfc_data
VARIABLE_NAMES = {'ps': 'fit_psfc_data'}

UNITS = {
    'fit_psfc_data': 'hPa',
    'fit_tcp_data': 'hPa',
    'fit_uv_data': 'm/s',
    'fit_spd_data': 'm/s',
    'fit_gust_data': 'm/s',
    'fit_t_data': 'K',
    'fit_sst_data': 'K',
    'fit_q_data': 'percent of qsaturation guess',
    'fit_pw_data': 'kg/m**2',
    'fit_gps_data': 'fractional difference',
}

HarvestedData = namedtuple(
    'HarvestedData',
    ['datetime', # datetime.datetime object (date and a time)
     'ensemble_member',
     'plevs_top', # pressures at the layer tops ([0.])
     'plevs_bot', # pressures at the layer bottoms ([2000.])
     'plevs_units',
     'variable', # e.g. fit_sst_data
     'statistic',
     'values', # one element list (total column)
     'units',
     'longname',
     'iteration', # GSI outer loop number (jiter)
     'usage', # used (asm), rejected (rej) or monitored (mon)
     'type', # prepbufr obs type, or 'all'
     'subtype', # None (aggregated over subtypes)
    ]
)


def to_number(text):
    """return a float, or NaN for Fortran overflow ('***') fields"""
    try:
        return float(text)
    except ValueError:
        return float('nan')


def cycle_from_filename(filename):
    """gsistats.YYYYMMDDHH_<member> -> (datetime, member)"""
    suffix = filename.split('.')[-1]
    try:
        date_str, member = suffix.split('_', 1)
        return datetime.strptime(date_str, '%Y%m%d%H'), member
    except ValueError as err:
        raise ValueError(f'{filename} is not a supported gsistat file name '
                         '(expected gsistats.YYYYMMDDHH_<member>)') from err


def variable_name(obs_label):
    return VARIABLE_NAMES.get(obs_label, f'fit_{obs_label}_data')


@dataclass
class GSIObsFitTotalsConfig(ConfigInterface):

    config_data: dict = field(default_factory=dict)

    def __post_init__(self):
        self.set_config()

    def set_config(self):
        self.harvest_filename = self.config_data.get('filename')
        self.stats_to_harvest = list(self.config_data.get('statistics')
                                     or VALID_STATISTICS)
        for stat in self.stats_to_harvest:
            if stat not in VALID_STATISTICS:
                raise KeyError(f'{stat} is not a supported statistic. Valid '
                               f'statistics: {VALID_STATISTICS}')
        # None harvests every variable found in the file
        self.vars_to_harvest = self.config_data.get('variables')
        self.types = [str(t) for t in self.config_data.get('types', ['all'])]


@dataclass
class GSIObsFitTotalsHv:

    config: GSIObsFitTotalsConfig = field(
        default_factory=GSIObsFitTotalsConfig)

    def get_data(self):
        cycle, member = cycle_from_filename(self.config.harvest_filename)
        with open(self.config.harvest_filename, encoding='utf-8') as f:
            rows = parse_o_g_rows(f)

        harvested_data = list()
        for (variable, jiter, usage, obs_type), stats in aggregate(
                rows).items():
            if (self.config.vars_to_harvest is not None
                    and variable not in self.config.vars_to_harvest):
                continue
            if obs_type not in self.config.types:
                continue
            for stat in self.config.stats_to_harvest:
                harvested_data.append(HarvestedData(
                    cycle, member, [0.], [2000.], 'hPa', variable, stat,
                    [stats[stat]],
                    None if stat == 'count' else UNITS.get(variable),
                    f'fit of {variable[4:-5]} data', jiter, usage, obs_type,
                    None))
        return harvested_data


def parse_o_g_rows(lines):
    """return {(variable, jiter, usage, type, subtype): {stat: value}} for the
    total column of every o-g row in the file
    """
    rows = defaultdict(dict)
    block_label = None # obs label of the last typed row ('all' rows are blank)
    for line in lines:
        parts = line.split()
        if len(parts) < 5 or parts[0] != 'o-g' or not parts[1].isdigit():
            continue
        if parts[2] in USAGES and parts[3] == 'all':
            label, usage, obs_type, subtype = block_label, parts[2], 'all', ''
            values = parts[4:]
        elif parts[3] in USAGES and len(parts) > 6:
            label, usage, obs_type, subtype = parts[2], parts[3], parts[4], \
                parts[5]
            block_label = label
            values = parts[6:]
        else: # e.g. radiance ('o-g 01 rad') or ozone ('o-g 01 oz') rows
            continue
        if label is None:
            continue

        key = (variable_name(label), int(parts[1]), usage, obs_type, subtype)
        if values[0] in VALID_STATISTICS: # multi-level: last layer is total
            rows[key][values[0]] = to_number(values[-1])
        else:
            rows[key].update(zip(VALID_STATISTICS,
                                 [to_number(v) for v in values[:5]]))
    return rows


def aggregate(rows):
    """combine subtypes: {(variable, jiter, usage, type): {stat: value}}"""
    sums = defaultdict(lambda: defaultdict(float))
    for (variable, jiter, usage, obs_type, _), stats in rows.items():
        count = stats.get('count', 0.)
        total = sums[(variable, jiter, usage, obs_type)]
        total['count'] += count
        for stat in ('bias', 'cpen', 'qcpen'):
            total[stat] += count * stats.get(stat, math.nan)
        total['rms'] += count * stats.get('rms', math.nan) ** 2

    results = dict()
    for key, total in sums.items():
        count = total['count']
        results[key] = {'count': count}
        for stat in ('bias', 'cpen', 'qcpen'):
            results[key][stat] = total[stat] / count if count else math.nan
        results[key]['rms'] = (math.sqrt(total['rms'] / count) if count
                               else math.nan)
    return results
