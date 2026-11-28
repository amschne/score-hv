"""Copyright 2023 NOAA
All rights reserved.

Collection of methods to facilitate file/object retrieval
"""

from collections import namedtuple

from score_hv.harvesters.innov_netcdf import InnovStatsCfg, InnovStatsHv
from score_hv.harvesters.obs_log import ObsInfoCfg, ObsInfoHv
from score_hv.harvesters.inc_logs import LogIncCfg, LogIncHv
from score_hv.harvesters.daily_bfg import DailyBFGConfig, DailyBFGHv
from score_hv.harvesters.gsi_obs_fit_totals import GSIObsFitTotalsConfig, GSIObsFitTotalsHv
from score_hv.harvesters.soca_diags import SOCADiagsConfig, SOCADiagsHv
from score_hv.harvesters.gsi_satellite_radiance_channel import GSISatelliteRadianceChannelConfig, GSISatelliteRadianceChannelHv
from score_hv.harvesters.gsi_conventional_obs import GSIConvObsConfig, GSIConvObsHv
from score_hv.harvesters.ioda_meta_netcdf import IodaMetaCfg, IodaMetaHv
from score_hv.harvesters.wod_insitu_meta_netcdf import WodInsituMetaCfg, WodInsituMetaHv
from score_hv.harvesters.ozone_meta_netcdf import OzoneMetaCfg, OzoneMetaHv

NAMED_TUPLES_LIST = 'tuples_list'
PANDAS_DATAFRAME = 'pandas_dataframe'
INNOV_NETCDF = 'innov_stats_netcdf'
OBS_INFO_LOG = 'obs_info_log'
INC_LOGS = 'inc_logs'
DAILY_BFG = 'daily_bfg'
GSI_OBS_FIT_TOTALS = 'gsi_obs_fit_totals'
SOCA_DIAGS = 'soca_diags'
GSI_SATELLITE_RADIANCE_CHANNEL = 'gsi_satellite_radiance_channel'
GSI_CONVENTIONAL_OBS = 'gsi_conventional_obs'
IODA_META_NETCDF = 'ioda_meta_netcdf'
WOD_INSITU_META_NETCDF = 'wod_insitu_meta_netcdf'
OZONE_META_NETCDF = 'ozone_meta_netcdf'

Harvester = namedtuple('Harvester', ('name', 'config_handler', 'data_parser'),)

harvester_registry = {INNOV_NETCDF: Harvester(
                         'innovation statistics for temperature, spechumid, '
                          'uvwind, and salinity (netcdf)',
                          InnovStatsCfg,
                          InnovStatsHv
                          ),
                      OBS_INFO_LOG: Harvester(
                          'observation information for pressure, specific '
                          'humidity, temperature, height, wind components, '
                          'precipitable h2o, and relative humidity (log)',
                          ObsInfoCfg,
                          ObsInfoHv
                          ),
                      INC_LOGS: Harvester(
                          'increment descriptive statistics from '
                          'log files',
                          LogIncCfg,
                          LogIncHv
                          ),
                      DAILY_BFG: Harvester(
                          'Daily mean statistics from background forecast',
                          DailyBFGConfig,
                          DailyBFGHv
                          ),
                      GSI_OBS_FIT_TOTALS: Harvester(
                          'Total column o-g count, bias, rms and penalties '
                          'by obs type, usage and outer loop from the GSI '
                          'gsistat file',
                          GSIObsFitTotalsConfig,
                          GSIObsFitTotalsHv
                          ),
                      SOCA_DIAGS: Harvester(
                          'Statistics from SOCA diagnostics files',
                          SOCADiagsConfig,
                          SOCADiagsHv
                          ),
                      GSI_SATELLITE_RADIANCE_CHANNEL: Harvester(
                          'Satellite radiance statistics by channel from the '
                          'GSI analysis fit files',
                          GSISatelliteRadianceChannelConfig,
                          GSISatelliteRadianceChannelHv
                          ),
                      GSI_CONVENTIONAL_OBS: Harvester(
                          'Conventional observation departure statistics from '
                          'the GSI analysis fit files',
                          GSIConvObsConfig,
                          GSIConvObsHv
                          ),
                      IODA_META_NETCDF: Harvester(
                          'meta data contained in ioda formatted netcdf files',
                          IodaMetaCfg,
                          IodaMetaHv
                          ),
                      WOD_INSITU_META_NETCDF: Harvester(
                          'meta data contained in wod insitu netcdf files',
                          WodInsituMetaCfg,
                          WodInsituMetaHv),
                      OZONE_META_NETCDF: Harvester(
                          'meta data in netcdf files containing ozone data',
                          OzoneMetaCfg,
                          OzoneMetaHv),
                      }