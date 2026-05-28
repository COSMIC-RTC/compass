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


from abc import ABC, abstractmethod
import threading
from shesha.sutra_wrap import carma_context


class GenericSupervisor(ABC):
    """This class defines generic methods and behavior of a supervisor
    It is not intended to be instantiated as it is : prefer to build
    a supervisor class inheriting from it. This approach allows to build multiple
    supervisors with various components and less effort

    Attributes:
        context : (CarmaContext) : a CarmaContext instance

        config : (config) : Parameters structure

        is_init : (bool) : Flag equals to True if the supervisor has already been initialized

        iter : (int) : Frame counter
    """

    def __init__(self, config):
        """Init the a supervisor

        Args:
            config : (config module) : Configuration module

        """
        self.context = None
        self.config = config
        self.is_init = False
        self.iter = 0
        self._pause_event = threading.Event()  # set = pause requested
        self._loop_running = False

        if self.config.p_loop.devices.size > 1:
            self.context = carma_context.get_instance_ngpu(
                self.config.p_loop.devices.size, self.config.p_loop.devices
            )
        else:
            self.context = carma_context.get_instance_1gpu(self.config.p_loop.devices[0])
        self.force_context()

        self._init_components()

    def get_config(self):
        """Returns the configuration in use, in a supervisor specific format ?

        Returns:
            config : (config module) : Current supervisor configuration
        """
        return self.config

    def get_frame_counter(self) -> int:
        """Return the current iteration number of the loop

        Returns:
            framecounter : (int) : Number of iteration already performed
        """
        return self.iter

    def pause_loop(self) -> None:
        """Ask the supervisor thread to pause before the next iteration."""
        self._pause_event.set()

    def resume_loop(self) -> None:
        """Resume the supervisor thread."""
        self._pause_event.clear()

    def is_loop_running(self) -> bool:
        """Return True if the supervisor thread is actively iterating."""
        return self._loop_running

    def set_loop_running(self, val: bool) -> None:
        self._loop_running = val

    def force_context(self) -> None:
        """Active all the GPU devices specified in the parameters file"""
        if self.context is not None:
            current_device = self.context.active_device
            for device in range(len(self.config.p_loop.devices)):
                self.context.set_active_device_force(device)
            self.context.set_active_device(current_device)

    @abstractmethod
    def _init_components(self) -> None:
        """Initialize all the components"""
        self.is_init = True
