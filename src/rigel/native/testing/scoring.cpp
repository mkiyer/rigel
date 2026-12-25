// testing/scoring.cpp — `_scoring_impl.testing`: the scorer's constants, bound for the tests that hold them to their
// definitions or need inputs past a limit. Production never reads them from here.

#include <nanobind/nanobind.h>

#include "constants.h"
#include "testing/bind_testing.h"

namespace nb = nanobind;

void rigel::bind_testing(nb::module_ m) {
    m.attr("LOG_HALF") = rigel::LOG_HALF;
    m.attr("CANDIDATES_PER_TASK") = rigel::CANDIDATES_PER_TASK;
    m.attr("ROWS_PER_TASK") = rigel::ROWS_PER_TASK;
}
