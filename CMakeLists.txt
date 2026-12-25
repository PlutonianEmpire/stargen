cmake_minimum_required(VERSION 3.10)

project(stargen_2014)

set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} ${CMAKE_SOURCE_DIR})

find_package(GSL REQUIRED)
include_directories(${GSL_INCLUDE_DIRS})
set(LIBS ${LIBS} ${GSL_LIBRARIES})

add_executable(stargen accrete.cpp andromeda.cpp andromeda2.c cham.cpp cham_m31.cpp cham_m33.cpp cham_m81.cpp cham_ngc300.cpp cham_ngc404.cpp cham_ring_universe.cpp display.cpp dole.cpp elements.cpp enviro.cpp gas_radius_helpers.cpp ic3094.cpp ic3094_2.c jimb.cpp main.cpp Planetary_Habitability_Laboratory.cpp planets.cpp radius_tables.cpp ring_universe.cpp ring_universe2.c solid_radius_helpers.cpp solstation.cpp stargen.cpp star_temps.cpp star_trek.cpp structs.cpp utils.cpp workers.cpp)

target_link_libraries(stargen ${LIBS})

# credits.txt is put together from the files in the credits folder
set(CREDITS_PARTS credits/people.txt credits/sources.txt credits/software.txt credits/history.txt)
add_custom_command(
  OUTPUT ${CMAKE_BINARY_DIR}/credits.txt
  COMMAND ${CMAKE_COMMAND} -DPARTS_DIR=${CMAKE_SOURCE_DIR}/credits -DOUTPUT=${CMAKE_BINARY_DIR}/credits.txt -P ${CMAKE_SOURCE_DIR}/credits/make_credits.cmake
  DEPENDS ${CREDITS_PARTS} credits/make_credits.cmake
  COMMENT "Writing credits.txt"
  VERBATIM)
add_custom_target(credits_file ALL DEPENDS ${CMAKE_BINARY_DIR}/credits.txt)

install(TARGETS stargen RUNTIME DESTINATION bin)
install(DIRECTORY html ref DESTINATION bin)
install(FILES ${CMAKE_BINARY_DIR}/credits.txt DESTINATION bin)
