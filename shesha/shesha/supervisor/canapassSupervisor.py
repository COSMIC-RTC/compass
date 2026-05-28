#
# This file is part of COMPASS <https://github.com/COSMIC-RTC/compass>
#
# COMPASS is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# COMPASS is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
# See the GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with COMPASS. If not, see <https://www.gnu.org/licenses/>.
#
# Copyright (C) 2011-2025 COSMIC Team

"""
Initialization and execution of a CANAPASS supervisor

Usage:
  canapassSupervisor.py <parameters_filename> [options]

with 'parameters_filename' the path to the parameters file

Options:
  -h, --help                Show this help message and exit
  --rpyc                    Start an rpyc server (port 18862) using CanapassSupervisor
                            (GENERIC controller). Without this flag, CompassSupervisor
                            is used with the controller type defined in the config.
  -f, --freq freq           change the frequency of the loop
  -d, --delay delay         change the delay of the loop
  -s, --spiders spiders     change the spiders size
  -n, --nxsub nxsub         change the number of pixels in subap
  -p, --pupsep pupsep       change the distance between subap center and frame center
  -g, --gsmag gsmag         change guide star magnitude
  -r, --rmod rmod           change modulation radius
  -x, --offaxis offaxis     change all targets position along x axis
  -r0,--setr0 setr0        change the global r0
"""

import numpy as np
import rpyc
from rpyc.utils.server import ThreadedServer

from subprocess import Popen, PIPE

import shesha.constants as scons

from shesha.supervisor.compassSupervisor import CompassSupervisor

# from carma.obj import obj_Double2D
# from carma.magma import syevd_Double, svd_host_Double
# from carma.context import context as carma_context

# from carma.hppost_obj import host_obj_Double1D, host_obj_Double2D


class CanapassRpycService(rpyc.Service):
    """rpyc service exposing the CanapassSupervisor and its sub-objects.

    Clients access attributes via ``conn.root.<name>``, e.g.
    ``conn.root.supervisor``, ``conn.root.supervisor_rtc``.
    ``allow_public_attrs`` in the server config makes every public attribute
    automatically accessible without explicit ``exposed_`` methods.
    """

    def __init__(self, supervisor: "CanapassSupervisor") -> None:
        self.supervisor = supervisor
        self.supervisor_rtc = supervisor.rtc
        self.supervisor_wfs = supervisor.wfs
        self.supervisor_target = supervisor.target
        self.supervisor_dms = supervisor.dms
        self.supervisor_config = supervisor.config


class CanapassSupervisor(CompassSupervisor):
    def __init__(self, config) -> None:
        print("switching to a generic controller")
        config.p_controllers[0].type = scons.ControllerType.GENERIC
        CompassSupervisor.__init__(self, config)

    def connectRpycService(self, port: int = 18862) -> None:
        """Start an rpyc ThreadedServer exposing this supervisor.

        Blocks until the server is stopped (call from a thread or the main
        block).  Clients connect with::

            import rpyc
            conn = rpyc.connect(host, port,
                                config={"allow_public_attrs": True,
                                        "allow_pickle": True})
            supervisor = conn.root.supervisor
            supervisor_rtc = conn.root.supervisor_rtc

        Args:
            port: TCP port to listen on. Default is 18862.
        """
        service = CanapassRpycService(self)
        server = ThreadedServer(
            service,
            port=port,
            protocol_config={
                "allow_public_attrs": True,
                "bind_threads": False,
                "allow_pickle": True,
            },
        )
        print(f"Starting rpyc server on port {port}")
        server.start()



class loopHandler:
    def __init__(self):
        pass

    def start(self):
        pass

    def stop(self):
        pass

    def alive(self):
        return "alive"


if __name__ == "__main__":
    from docopt import docopt
    from shesha.config import ParamConfig

    arguments = docopt(__doc__)
    config = ParamConfig(arguments["<parameters_filename>"])
    if arguments["--freq"]:
        print("Warning changed frequency loop to: ", arguments["--freq"])
        config.p_loop.set_ittime(1 / float(arguments["--freq"]))
    if arguments["--delay"]:
        print("Warning changed delay loop to: ", arguments["--delay"])
        config.p_controllers[0].set_delay(float(arguments["--delay"]))
    if arguments["--spiders"]:
        print("Warning changed spiders size to: ", arguments["--spiders"])
        config.p_tel.set_t_spiders(float(arguments["--spiders"]))
    if arguments["--nxsub"]:
        print(
            "Warning changed number of pixels per subaperture to: ",
            arguments["--nxsub"],
        )
        config.p_wfss[0].set_nxsub(int(arguments["--nxsub"]))
    if arguments["--pupsep"]:
        print(
            "Warning changed distance between subaperture center and frame center to: ",
            arguments["--pupsep"],
        )
        config.p_wfss[0].set_pyr_pup_sep(int(arguments["--pupsep"]))
    if arguments["--gsmag"]:
        print("Warning changed guide star magnitude to: ", arguments["--gsmag"])
        config.p_wfss[0].set_gsmag(float(arguments["--gsmag"]))
    if arguments["--setr0"]:
        print("Warning changed r0 to: ", arguments["--setr0"])
        config.p_atmos.set_r0(float(arguments["--setr0"]))
    if arguments["--rmod"]:
        print("Warning changed modulation radius to: ", arguments["--rmod"])
        rMod = int(arguments["--rmod"])
        nbPtMod = int(np.ceil(int(rMod * 2 * 3.141592653589793) / 4.0) * 4)
        config.p_wfss[0].set_pyr_npts(nbPtMod)
        config.p_wfss[0].set_pyr_ampl(rMod)
    if arguments["--offaxis"]:
        print("Warning changed target x position: ", arguments["--offaxis"])
        config.p_targets[0].set_xpos(float(arguments["--offaxis"]))
        config.p_targets[1].set_xpos(float(arguments["--offaxis"]))
        config.p_targets[2].set_xpos(float(arguments["--offaxis"]))

    if arguments["--rpyc"]:
        supervisor = CanapassSupervisor(config)
        supervisor.connectRpycService(port=18862)
    else:
        supervisor = CompassSupervisor(config)
