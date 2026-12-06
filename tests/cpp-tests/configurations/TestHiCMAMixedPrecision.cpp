#include <catch2/catch_all.hpp>
#include <configurations/HiCMAMixedPrecision.hpp>
#include <algorithm>
#include <configurations/Configurations.hpp>
using exageostat::configurations::HiCMAMixedPrecisionArguments;
TEST_CASE("HiCMA-X presets select all six independent mode/format combinations") {
    for (const auto &mode : {std::string("offline"), std::string("online")}) {
        for (const auto &variant : {std::string("base"), std::string("tuned"), std::string("tuned-mx")}) {
            const auto args = HiCMAMixedPrecisionArguments(mode + "-" + variant, 40960, 4096, 1, 6);
            auto value = [&](const std::string &key) {
                auto it = std::find(args.begin(), args.end(), key);
                return it == args.end() ? std::string() : *std::next(it);
            };
            REQUIRE(value("--adaptive_decision_runtime") == (mode == "online" ? "1" : "0"));
            REQUIRE(value("--kind_of_cholesky") == (mode == "offline" ? "8" : ""));
            REQUIRE(value("--operand_cache") == (variant == "base" ? "0" : "-1"));
            REQUIRE(value("--gemm_sp") == (variant == "base" ? "" : "bf16x9"));
            REQUIRE(value("--mx_format") == (variant == "tuned-mx" ? "mxfp8" : ""));
            REQUIRE(value("--fp8_scaling") == (variant == "tuned-mx" ? "" : "0"));
        }
    }
    REQUIRE(HiCMAMixedPrecisionArguments("none", 1, 1, 0, 0).empty());
    REQUIRE_THROWS_AS(HiCMAMixedPrecisionArguments("typo", 8192, 4096, 1, 6), std::invalid_argument);
    REQUIRE_THROWS_AS(HiCMAMixedPrecisionArguments("online-base", 8193, 4096, 1, 6), std::invalid_argument);
    REQUIRE_THROWS_AS(HiCMAMixedPrecisionArguments("offline-base", 8192, 4096, 0, 6), std::invalid_argument);
    REQUIRE_THROWS_AS(HiCMAMixedPrecisionArguments("offline-base", 8192, 4096, 1, 0), std::invalid_argument);
}

TEST_CASE("HiCMA-X preset CLI reaches application configuration") {
#if !DEFAULT_RUNTIME
    for (const std::string preset : {"offline-base", "online-base", "offline-tuned", "online-tuned", "offline-tuned-mx", "online-tuned-mx"}) {
        std::vector<std::string> args = {"test", "--N=40960", "--dts=4096", "--gpus=1", "--accuracy=6", "--mp_configuration=" + preset};
        std::vector<char *> argv;
        for (auto &arg : args) argv.push_back(arg.data());
        exageostat::configurations::Configurations config;
        config.InitializeArguments(static_cast<int>(argv.size()), argv.data());
        REQUIRE(config.GetMPConfiguration() == preset);
        REQUIRE(config.GetAccuracy() == 6);
        REQUIRE(config.GetDenseTileSize() == 4096);
    }
#endif
}
