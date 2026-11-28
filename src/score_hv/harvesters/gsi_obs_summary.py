"""Harvest the per observation type summary lines that the GSI writes to the
gsistat file (statsconv.f90) once per outer loop (jiter):

     number of    wind obs that failed gross test =    123 nonlin qc test =      4
     type uv      jiter   1 nread   1234567 nkeep  987654 num 1975308
     type uv      pen=  0.1234...E+07 qcpen=  0.1234...E+07 r=   1.0123  qcr=   1.0034

jiter 1 is computed from the background (O-B); jiter miter+1 is computed from
the final analysis (O-A).

Notes on the GSI output:
  * the "failed gross test" line (format 925) is written just before the
    "type ... jiter" line (format 950) of the same block, but uses a different
    label (e.g., 'wind', 'temp', 'p.w.') so it is matched by position.
  * synthetic TC MSLP (tcp, fort.214) is written with the label 'psfc', the
    same as surface pressure (fort.201). gsistat is built with
    `cat fort.2*`, so a 'psfc' block that follows any other obs type block,
    or whose o-g rows are labeled 'tcp', is reported as 'tcp'.
  * for uv, 'num' counts u and v separately (2 x the number of wind obs).
  * Fortran writes '*' when an integer overflows its field; such values are
    returned as NaN.
"""

import re
from collections import namedtuple
from dataclasses import dataclass, field
from datetime import datetime

from score_hv.config_base import ConfigInterface

HARVESTER_NAME = 'gsi_obs_summary'

STATISTICS = { # name: longname
    'nread': 'number of obs read',
    'nkeep': 'number of obs kept after data selection and thinning',
    'nassim': 'number of obs assimilated (u and v counted separately)',
    'penalty': 'total penalty (cost function) contribution',
    'qc_penalty': 'total nonlinear qc penalty contribution',
    'penalty_per_ob': 'penalty per assimilated ob',
    'qc_penalty_per_ob': 'nonlinear qc penalty per assimilated ob',
    'n_gross_fail': 'number of obs that failed the gross check',
    'n_nonlinqc_fail': 'number of obs that failed nonlinear qc',
    'n_statsqc_fail_nh': 'number of gps obs that failed stats qc in the NH',
    'n_statsqc_fail_sh': 'number of gps obs that failed stats qc in the SH',
    'n_statsqc_fail_tr': 'number of gps obs that failed stats qc in the TR',
}
VALID_STATISTICS = tuple(STATISTICS)

HarvestedData = namedtuple(
    'HarvestedData',
    ['datetime', # cycle time (datetime.datetime)
     'ensemble_member',
     'obs_type', # GSI summary label, e.g. psfc, tcp, uv, spd, t, q, pw, sst,
                 # gps_ref, gps_bnd
     'iteration', # GSI outer loop counter (jiter)
     'statistic',
     'value',
     'units',
     'longname',
    ]
)

RE_FAIL = re.compile(r'number of\s+(.*?)\s+obs that failed gross test =\s*'
                     r'(\S+)\s+nonlin qc test =\s*(\S+)')
RE_STATSQC = re.compile(r'number of gps obs failed stats qc in (NH|SH|TR) ='
                        r'\s*(\S+)')
RE_COUNTS = re.compile(r'^\s*type\s+(\S+)\s+jiter\s+(\S+)\s+nread\s+(\S+)\s+'
                       r'nkeep\s+(\S+)\s+num\s+(\S+)')
RE_PENALTY = re.compile(r'^\s*type\s+(\S+)\s+pen=\s*(\S+)\s+qcpen=\s*(\S+)\s+'
                        r'r=\s*(\S+)\s+qcr=\s*(\S+)')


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


@dataclass
class GSIObsSummaryConfig(ConfigInterface):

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
        # None harvests every obs type found in the file
        self.obs_types = self.config_data.get('obs_types')


@dataclass
class GSIObsSummaryHv:

    config: GSIObsSummaryConfig = field(default_factory=GSIObsSummaryConfig)

    def get_data(self):
        cycle, member = cycle_from_filename(self.config.harvest_filename)
        with open(self.config.harvest_filename, encoding='utf-8') as f:
            records = parse_summary(f)

        harvested_data = list()
        for (obs_type, jiter), stats in records.items():
            if (self.config.obs_types is not None
                    and obs_type not in self.config.obs_types):
                continue
            for stat in self.config.stats_to_harvest:
                if stat not in stats:
                    continue
                harvested_data.append(HarvestedData(
                    cycle, member, obs_type, jiter, stat, stats[stat],
                    None, STATISTICS[stat]))
        return harvested_data


def parse_summary(lines):
    """return {(obs_type, jiter): {statistic: value}} in file order"""
    records = dict()
    pending = dict() # 925/920 counts waiting for their 950 line
    current = None # key of the last 950 line
    seen_other_than_psfc = False
    tcp_rows = False # o-g rows labeled 'tcp' since the last 951 line

    for line in lines:
        parts = line.split()
        if len(parts) > 2 and parts[0] == 'o-g' and parts[2] == 'tcp':
            tcp_rows = True
            continue

        match = RE_FAIL.search(line)
        if match:
            pending['n_gross_fail'] = to_number(match.group(2))
            pending['n_nonlinqc_fail'] = to_number(match.group(3))
            continue

        match = RE_STATSQC.search(line)
        if match:
            pending[f'n_statsqc_fail_{match.group(1).lower()}'] = to_number(
                match.group(2))
            continue

        match = RE_COUNTS.match(line)
        if match:
            obs_type = match.group(1)
            if obs_type == 'psfc' and (seen_other_than_psfc or tcp_rows):
                obs_type = 'tcp'
            elif obs_type != 'psfc':
                seen_other_than_psfc = True
            current = (obs_type, int(match.group(2)))
            records[current] = dict(pending,
                                    nread=to_number(match.group(3)),
                                    nkeep=to_number(match.group(4)),
                                    nassim=to_number(match.group(5)))
            pending = dict()
            continue

        match = RE_PENALTY.match(line)
        if match and current is not None:
            records[current].update(
                penalty=to_number(match.group(2)),
                qc_penalty=to_number(match.group(3)),
                penalty_per_ob=to_number(match.group(4)),
                qc_penalty_per_ob=to_number(match.group(5)))
            current = None
            tcp_rows = False
    return records
