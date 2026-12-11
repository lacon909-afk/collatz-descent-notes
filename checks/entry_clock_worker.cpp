#include <cstdint>
#include <iostream>
#include <limits>
#include <string>

int main(int argc, char** argv) {
    if (argc != 3) {
        return 2;
    }
    const std::uint64_t bound = std::stoull(argv[1]);
    const std::uint64_t step_limit = std::stoull(argv[2]);
    constexpr auto maximum = std::numeric_limits<std::uint64_t>::max();
    if (bound > maximum - 12 || step_limit == maximum) {
        return 2;
    }

    std::uint64_t count = 0;
    std::uint64_t latest_clock = 0;
    std::uint64_t latest_start = 0;
    for (std::uint64_t start = 39; start <= bound; start += 12) {
        ++count;
        auto value = start;
        const auto target = start + 4;
        std::uint64_t clock = 1;
        for (; clock <= step_limit; ++clock) {
            if (value & 1) {
                const auto increment = (value >> 1) + 1;
                if (value > maximum - increment) {
                    std::cout << "overflow " << start << ' ' << value << ' ' << clock - 1 << '\n';
                    break;
                }
                value += increment;
            } else {
                value >>= 1;
            }
            if (value < start) {
                if (clock > latest_clock) {
                    latest_clock = clock;
                    latest_start = start;
                }
                break;
            }
            if (value == target) {
                std::cout << "entry " << start << ' ' << clock << '\n';
                break;
            }
        }
        if (clock > step_limit) {
            std::cout << "pending " << start << '\n';
        }
    }
    std::cout << "summary " << count << ' ' << latest_clock << ' ' << latest_start << '\n';
}
