// log_gamma.h — the log-gamma function for code that runs on several threads.
#pragma once

#include <cmath>

// Some Apple SDKs export lgamma_r without declaring it in the default math headers.
#if defined(__APPLE__)
extern "C" double lgamma_r(double, int*);
#endif

namespace rigel {

// std::lgamma can store its sign in process-wide signgam, which concurrent workers would race on. The sign stays local
// and unread: every argument here is positive.
inline double log_gamma(double x) {
    int sign;
    return ::lgamma_r(x, &sign);
}

}  // namespace rigel
