"""Harvest the ozone fit statistics that the GSI writes to the gsistat file
(statsoz.f90, fort.206) once per outer loop (jiter):

    OUTER ITERATION jiter=    1
    ozone total   penalty_all=   1234.5678...
    ozone total qcpenalty_all=   1234.5678...
        1   1 sbuv8_n19              12      0    1.234  0.1234E+02 ...
        it     sat        inst        # read    # keep   # assim ...
    o-g 01 oz  n19         sbuv8_n19          ...

Per sensor (nusis) and level (nulev, 0 for total column) rows (format 1102):
count, number of obs that failed the gross check, obs error (negative when
the level is monitored, iuse_oz /= 1), mean obs, mean guess, mean o-g (bias),
penalty per ob, rms and standard deviation of o-g.

Per dataset summary rows (format 1115): number of obs read, kept and
assimilated, penalty, penalty per ob, nonlinear qc penalty and number of obs
that failed nonlinear qc.

jiter 1 is computed from the background (O-B); jiter miter+1 is computed from
the final analysis (O-A).
"""

from collections import namedtuple
from dataclasses import dataclass, field
from datetime import datetime

from score_hv.config_base import ConfigInterface

HARVESTER_NAME = 'gsi_ozone'

LEVEL_STATISTICS = {
    'count': 'number of obs',
    'n_gross_fail': 'number of obs that failed the gross check',
    'obs_error': 'observation error',
    'obs_mean': 'mean observation',
    'ges_mean': 'mean guess',
    'bias': 'mean obs departure (o-g)',
    'penalty_per_ob': 'penalty per ob',
    'rms': 'root mean square obs departure (o-g)',
    'stdev': 'standard deviation of obs departure (o-g)',
}
SUMMARY_STATISTICS = {
    'nread': 'number of obs read',
    'nkeep': 'number of obs kept',
    'nassim': 'number of obs assimilated',
    'penalty': 'penalty',
    'penalty_per_ob': 'penalty per assimilated ob',
    'qc_penalty': 'nonlinear qc penalty',
    'n_nonlinqc_fail': 'number of obs that failed nonlinear qc',
}
TOTAL_STATISTICS = {
    'penalty': 'ozone total penalty',
    'qc_penalty': 'ozone total nonlinear qc penalty',
}
RECORDS = {'level': LEVEL_STATISTICS,
           'summary': SUMMARY_STATISTICS,
           'total': TOTAL_STATISTICS}

HarvestedData = namedtuple(
    'HarvestedData',
    ['datetime', # cycle time (datetime.datetime)
     'ensemble_member',
     'iteration', # GSI outer loop counter (jiter)
     'record', # 'level' (format 1102), 'summary' (format 1115) or 'total'
     'sensor', # nusis (level), <dtype>_<dplat> (summary) or None (total)
     'level', # nulev for level records (0 = total column), else None
     'usage', # 'asm' or 'mon' for level records, else None
     'statistic',
     'value',
     'longname',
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


@dataclass
class GSIOzoneConfig(ConfigInterface):

    config_data: dict = field(default_factory=dict)

    def __post_init__(self):
        self.set_config()

    def set_config(self):
        self.harvest_filename = self.config_data.get('filename')
        self.records = list(self.config_data.get('records') or RECORDS)
        for record in self.records:
            if record not in RECORDS:
                raise KeyError(f'{record} is not a supported record. Valid '
                               f'records: {tuple(RECORDS)}')
        self.stats_to_harvest = self.config_data.get('statistics')
        valid = set().union(*RECORDS.values())
        for stat in self.stats_to_harvest or []:
            if stat not in valid:
                raise KeyError(f'{stat} is not a supported statistic. Valid '
                               f'statistics: {sorted(valid)}')
        # None harvests every sensor found in the file
        self.sensors = self.config_data.get('sensors')


@dataclass
class GSIOzoneHv:

    config: GSIOzoneConfig = field(default_factory=GSIOzoneConfig)

    def get_data(self):
        cycle, member = cycle_from_filename(self.config.harvest_filename)
        with open(self.config.harvest_filename, encoding='utf-8') as f:
            rows = parse_statsoz(f)

        harvested_data = list()
        for jiter, record, sensor, level, usage, stats in rows:
            if record not in self.config.records:
                continue
            if (self.config.sensors is not None and sensor is not None
                    and sensor not in self.config.sensors):
                continue
            for stat, value in stats.items():
                if (self.config.stats_to_harvest is not None
                        and stat not in self.config.stats_to_harvest):
                    continue
                harvested_data.append(HarvestedData(
                    cycle, member, jiter, record, sensor, level, usage, stat,
                    value, RECORDS[record][stat]))
        return harvested_data


def parse_level_row(line):
    """format 1102: (1x,i4,i4,1x,a20,2i7,1x,f8.3,1x,6(e11.4,1x))"""
    svar = to_number(line[45:53])
    values = [to_number(v) for v in line[54:].split()]
    if len(values) != 6:
        raise ValueError(f'unexpected ozone level row: {line!r}')
    stats = dict(zip(('obs_mean', 'ges_mean', 'bias', 'penalty_per_ob',
                      'rms', 'stdev'), values))
    stats.update(count=to_number(line[30:37]),
                 n_gross_fail=to_number(line[37:44]),
                 obs_error=abs(svar))
    usage = 'asm' if svar > 0 else 'mon'
    return line[10:30].strip(), int(line[5:9]), usage, stats


def parse_summary_row(line):
    """format 1115: ('o-g',1x,i2.2,1x,'oz ',a11,1x,a10,1x,3(i9,1x),
    3(g12.5,1x),i8)"""
    values = [to_number(v) for v in line[33:].split()]
    if len(values) != 7:
        raise ValueError(f'unexpected ozone summary row: {line!r}')
    sensor = f'{line[22:32].strip()}_{line[10:21].strip()}'
    return sensor, dict(zip(SUMMARY_STATISTICS, values))


def parse_statsoz(lines):
    """return a list of (jiter, record, sensor, level, usage, {stat: value})"""
    rows = list()
    jiter = None
    in_ozone = False # inside a statsoz block (statsco uses the same header)
    totals = dict()
    for line in lines:
        if line.startswith('OUTER ITERATION jiter='):
            jiter = int(line.split('=')[1])
            in_ozone = False
        elif line.startswith('ozone total   penalty_all='):
            totals = {'penalty': to_number(line.split('=')[1])}
            in_ozone = True
        elif in_ozone and line.startswith('ozone total qcpenalty_all='):
            totals['qc_penalty'] = to_number(line.split('=')[1])
            rows.append((jiter, 'total', None, None, None, totals))
        elif in_ozone and line.startswith('o-g ') and line[7:10] == 'oz ':
            sensor, stats = parse_summary_row(line)
            rows.append((int(line[4:6]), 'summary', sensor, None, None,
                         stats))
        elif in_ozone and line[:9].strip().replace(' ', '').isdigit() \
                and len(line) > 54:
            sensor, level, usage, stats = parse_level_row(line)
            rows.append((jiter, 'level', sensor, level, usage, stats))
        elif in_ozone and 'it' in line and '# read' in line:
            continue # 1109 header between the level and summary rows
        else:
            in_ozone = False
    return rows
