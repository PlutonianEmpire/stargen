cmake_minimum_required(VERSION 3.10)

project(stargen_2014)

# Without this, CMake builds a program that is about 2.5 times slower
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Type of build" FORCE)
endif()

add_executable(stargen accrete.cpp andromeda.cpp andromeda2.c celestia_atmosphere.cpp cham.cpp cham_m31.cpp cham_m33.cpp cham_m81.cpp cham_ngc300.cpp cham_ngc404.cpp cham_ring_universe.cpp display.cpp dole.cpp elements.cpp enviro.cpp gas_radius_helpers.cpp ic3094.cpp ic3094_2.c jimb.cpp main.cpp Planetary_Habitability_Laboratory.cpp planets.cpp radius_tables.cpp ring_universe.cpp ring_universe2.c solid_radius_helpers.cpp solstation.cpp stargen.cpp star_temps.cpp star_trek.cpp structs.cpp utils.cpp workers.cpp)
target_sources(stargen PRIVATE albedo.cpp moons.cpp)

install(TARGETS stargen RUNTIME DESTINATION bin)
target_sources(stargen PRIVATE companions.cpp rings.cpp star_metallicities.cpp)
target_sources(stargen PRIVATE names.cpp)
install(DIRECTORY celestia DESTINATION bin)	# textures to copy into Celestia
install(DIRECTORY html ref DESTINATION bin)
target_sources(stargen PRIVATE belts.cpp comets.cpp)
target_sources(stargen PRIVATE spaceengine.cpp pak.cpp)
target_sources(stargen PRIVATE tides.cpp)
