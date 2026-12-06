#ifndef EXAGEOSTAT_HICMA_MIXED_PRECISION_HPP
#define EXAGEOSTAT_HICMA_MIXED_PRECISION_HPP

#include <stdexcept>
#include <string>
#include <vector>

namespace exageostat::configurations {
// Arguments must reach hicma_parsec_init: it validates hardware and resolves
// the string-valued MX format and GEMM emulation before allocating workspaces.
inline std::vector<std::string> HiCMAMixedPrecisionArguments(
        const std::string &preset, int n, int nb, int gpus, int accuracy) {
    if (preset == "none") return {};
    const bool offline = preset == "offline-base" || preset == "offline-tuned" || preset == "offline-tuned-mx";
    const bool online = preset == "online-base" || preset == "online-tuned" || preset == "online-tuned-mx";
    if (!offline && !online)
        throw std::invalid_argument("mp_configuration must be none, offline-base, online-base, offline-tuned, online-tuned, offline-tuned-mx, or online-tuned-mx");
    if (gpus < 1 || accuracy < 1 || nb < 1 || n < 1)
        throw std::invalid_argument("MP presets require gpus > 0, accuracy > 0, and positive N and dts");
    if (online && n % nb != 0)
        throw std::invalid_argument("Online MP requires N divisible by dts");
    const bool base = preset == "offline-base" || preset == "online-base";
    const bool mx = preset == "offline-tuned-mx" || preset == "online-tuned-mx";
    std::vector<std::string> args = {"--adaptive_memory", "1",
        "--adaptive_decision_runtime", online ? "1" : "0"};
    if (offline) args.insert(args.end(), {"--kind_of_cholesky", "8"});
    args.insert(args.end(), {"--operand_cache", base ? "0" : "-1"});
    if (mx) args.insert(args.end(), {"--mx_format", "mxfp8"});
    else args.insert(args.end(), {"--fp8_scaling", "0"});
    if (!base) args.insert(args.end(), {"--gemm_sp", "bf16x9"});
    return args;
}
}
#endif
