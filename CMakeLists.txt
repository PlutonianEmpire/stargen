cmake_minimum_required(VERSION 3.10)

project(stargen_2014)

set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} ${CMAKE_SOURCE_DIR})

find_package(GSL REQUIRED)
include_directories(${GSL_INCLUDE_DIRS})
set(LIBS ${LIBS} ${GSL_LIBRARIES})

add_executable(stargen accrete.cpp andromeda.cpp andromeda2.c cham.cpp cham_m31.cpp cham_m33.cpp cham_m81.cpp cham_ngc300.cpp cham_ngc404.cpp cham_ring_universe.cpp display.cpp dole.cpp elements.cpp enviro.cpp gas_radius_helpers.cpp ic3094.cpp ic3094_2.c jimb.cpp main.cpp Planetary_Habitability_Laboratory.cpp planets.cpp radius_tables.cpp ring_universe.cpp ring_universe2.c solid_radius_helpers.cpp solstation.cpp stargen.cpp star_temps.cpp star_trek.cpp structs.cpp utils.cpp workers.cpp)

target_link_libraries(stargen ${LIBS})

install(TARGETS stargen RUNTIME DESTINATION bin)
target_sources(stargen PRIVATE rings.cpp)
install(DIRECTORY celestia DESTINATION bin)	# textures to copy into Celestia
install(DIRECTORY html ref DESTINATION bin)
