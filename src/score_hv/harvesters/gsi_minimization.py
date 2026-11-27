"""methods to extract minimization (inner loop) diagnostics from the Gridpoint
Statistical Interpolation (GSI) analysis output (fort.220, part of gsistat)

The lines read are written by pcgsoi.f90 to iout_iter (fort.220):

    cost,grad,step,b,step? = jiter iter penalty grad stp b good|SMALL
    PCGSOI: WARNING **** Reset to steepest descent, ...
    Penalty increase or constant jiter iter penx pennorm
    Stepsize calculation terminates inner iteration - probable error

Each statistic is returned once per outer loop (jiter).
"""

import re
from collections import namedtuple
from dataclasses import dataclass
from dataclasses import field
from datetime import datetime

from score_hv.config_base import ConfigInterface

HARVESTER_NAME = 'gsi_minimization'

VALID_STATISTICS = {
    'initial_cost': 'cost function (penalty) at the first inner iteration',
    'final_cost': 'cost function (penalty) at the last inner iteration',
    'cost_reduction': 'final_cost / initial_cost',
    'initial_gradient': 'gradient norm at the first inner iteration',
    'final_gradient': 'gradient norm at the last inner iteration',
    'gradient_reduction': 'final_gradient / initial_gradient',
    'inner_iterations': 'number of the last inner iteration',
    'small_steps': 'inner iterations with a SMALL step size',
    'steepest_descent_resets': 'PCGSOI resets to steepest descent',
    'penalty_increase': '1 if the inner loop stopped on a penalty increase',
    'probable_error': '1 if the step size calculation ended the inner loop '
                      '(GSI: probable error)',
}

COST = re.compile(r'^\s*cost,grad,step,b,step\? =\s+(\d+)\s+(\d+)\s+(\S+)\s+(\S+)'
                  r'\s+\S+\s+\S+\s+(good|SMALL)')
RESET = 'Reset to steepest descent'
PENALTY_INCREASE = 'Penalty increase or constant'
PROBABLE_ERROR = 'terminates inner iteration - probable error'

GSIMinimizationStat = namedtuple(
    'GSIMinimizationStat', [
        'datetime',
        'ensemble_member',
        'outer_loop', # GSI outer loop number (jiter)
        'statistic',
        'value',
        'longname',
    ]
)


@dataclass
class GSIMinimizationConfig(ConfigInterface):

    config_data: dict = field(default_factory=dict)

    def __post_init__(self):
        self.set_config()

    def set_config(self):
        """ function to set configuration variables from given dictionary
        """
        self.harvest_filename = self.config_data.get('filename')
        self.stats_to_harvest = self.config_data.get('statistics')
        if self.stats_to_harvest is None:
            self.stats_to_harvest = list(VALID_STATISTICS)
        for stat in self.stats_to_harvest:
            if stat not in VALID_STATISTICS:
                raise KeyError(f"{stat} is not a supported statistic to "
                               "harvest from the GSI minimization output. "
                               "Valid statistics: "
                               f"{tuple(VALID_STATISTICS)}")


def parse_minimization(lines):
    """Return ``{outer_loop: {statistic: value}}`` from gsistat lines."""
    loops = dict()
    jiter = None
    for line in lines:
        match = COST.match(line)
        if match:
            jiter, it = int(match.group(1)), int(match.group(2))
            cost, grad = float(match.group(3)), float(match.group(4))
            stats = loops.setdefault(jiter, {
                'initial_cost': cost, 'initial_gradient': grad,
                'small_steps': 0, 'steepest_descent_resets': 0,
                'penalty_increase': 0, 'probable_error': 0})
            stats.update(final_cost=cost, final_gradient=grad,
                         inner_iterations=it)
            stats['small_steps'] += match.group(5) == 'SMALL'
        elif jiter is None:
            continue
        elif RESET in line:
            loops[jiter]['steepest_descent_resets'] += 1
        elif PENALTY_INCREASE in line:
            loops[jiter]['penalty_increase'] = 1
        elif PROBABLE_ERROR in line:
            loops[jiter]['probable_error'] = 1
    for stats in loops.values():
        stats['cost_reduction'] = (stats['final_cost'] / stats['initial_cost']
                                   if stats['initial_cost'] else float('nan'))
        stats['gradient_reduction'] = (
            stats['final_gradient'] / stats['initial_gradient']
            if stats['initial_gradient'] else float('nan'))
    return loops


@dataclass
class GSIMinimizationHv(object):
    """Harvester dataclass used to parse GSI minimization diagnostics from a
    gsistat file named gsistats.YYYYMMDDHH_<ensemble member>

    get_data returns a list of GSIMinimizationStat tuples
    """
    config: GSIMinimizationConfig = field(default_factory=GSIMinimizationConfig)

    def get_data(self):
        suffix = self.config.harvest_filename.split('.')[-1]
        try:
            cycle, member = suffix.split('_', 1)
            cycle = datetime.strptime(cycle, '%Y%m%d%H')
        except ValueError as err:
            raise ValueError(f'{self.config.harvest_filename} is not a '
                             'supported GSI fit file name (expected '
                             'gsistats.YYYYMMDDHH_<member>)') from err

        with open(self.config.harvest_filename, encoding='utf-8',
                  errors='replace') as f:
            loops = parse_minimization(f)

        return [GSIMinimizationStat(cycle, member, jiter, stat,
                                    loops[jiter][stat], VALID_STATISTICS[stat])
                for jiter in sorted(loops)
                for stat in self.config.stats_to_harvest]
