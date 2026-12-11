cmake_minimum_required(VERSION 3.25)
if(NOT DEFINED CMAKE_CXX_COMPILER AND NOT DEFINED ENV{CXX})
  set(CMAKE_CXX_COMPILER /usr/bin/clang++-14 CACHE FILEPATH "C++ compiler")
endif()
project(thermal_handoff LANGUAGES CXX)
option(THERMAL_ASAN "Enable AddressSanitizer" OFF)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
add_compile_options(-Wall -Wextra -Wpedantic -Werror)
if(THERMAL_ASAN)
  add_compile_options(-fsanitize=address -fno-omit-frame-pointer -fno-pie)
  add_link_options(-fsanitize=address -no-pie)
endif()
add_library(thermal
  model/config.cpp
  thermal/operator.cpp
  thermal/integrate.cpp
  evidence/exposure.cpp
  evidence/field-review.cpp
  evidence/survey.cpp
  evidence/contact-review.cpp
  continuity/checkpoint.cpp
  continuity/report.cpp
  continuity/files.cpp)
target_include_directories(thermal PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
add_executable(thermal-handoff app/main.cpp)
target_link_libraries(thermal-handoff PRIVATE thermal)
include(CTest)
if(BUILD_TESTING)
  add_executable(thermal-tests tests/main.cpp tests/numerics.cpp tests/continuity.cpp tests/contract.cpp tests/contact.cpp)
  target_link_libraries(thermal-tests PRIVATE thermal)
  foreach(suite numerics continuity contract contact)
    add_test(NAME ${suite} COMMAND thermal-tests ${suite})
  endforeach()
  add_test(NAME representative-boundary COMMAND thermal-handoff run
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/handoff.therm" "${CMAKE_CURRENT_BINARY_DIR}/handoff.report")
  add_test(NAME representative-verification COMMAND thermal-handoff verify
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/handoff.therm" "${CMAKE_CURRENT_BINARY_DIR}/handoff.report")
  set_tests_properties(representative-verification PROPERTIES DEPENDS representative-boundary)

  set(contact_fixtures contact-plate contact-gap contact-pressure contact-unchanged)
  add_test(NAME contact-plate-reference COMMAND thermal-handoff plate-check
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/contact-plate.therm")
  foreach(scene contact-gap contact-pressure contact-unchanged)
    add_test(NAME ${scene}-run COMMAND thermal-handoff run
      "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/${scene}.therm"
      "${CMAKE_CURRENT_BINARY_DIR}/${scene}.report")
    add_test(NAME ${scene}-verify COMMAND thermal-handoff verify
      "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/${scene}.therm"
      "${CMAKE_CURRENT_BINARY_DIR}/${scene}.report")
    set_tests_properties(${scene}-verify PROPERTIES DEPENDS ${scene}-run)
  endforeach()
  add_test(NAME contact-gap-pause COMMAND thermal-handoff pause
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/contact-gap.therm" 1
    "${CMAKE_CURRENT_BINARY_DIR}/contact-gap.checkpoint")
  add_test(NAME contact-gap-audit COMMAND thermal-handoff contact-audit
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/contact-gap.therm"
    "${CMAKE_CURRENT_BINARY_DIR}/contact-gap.checkpoint")
  set_tests_properties(contact-gap-audit PROPERTIES DEPENDS contact-gap-pause)
  if(THERMAL_ASAN)
    # The container forbids ptrace; keep address checking active and disable
    # LeakSanitizer so the documented ctest flow runs unattended.
    set_property(TEST numerics continuity contract contact
      representative-boundary representative-verification contact-plate-reference
      contact-gap-run contact-gap-verify contact-pressure-run contact-pressure-verify
      contact-unchanged-run contact-unchanged-verify contact-gap-pause contact-gap-audit
      PROPERTY ENVIRONMENT "ASAN_OPTIONS=detect_leaks=0:halt_on_error=1")
  endif()
endif()
