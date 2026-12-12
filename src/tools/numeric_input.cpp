#include "numeric_input.h"

#include <algorithm>
#include <fstream>
#include <stdexcept>

namespace mbspec {

ResponseTable read_response(const std::string& filename, double cutoff, int time_digits)
{
    std::ifstream input(filename);
    if (!input)
        throw std::runtime_error("could not open response file '" + filename + "'");

    ResponseTable response;
    size_t line_number = 0;
    double first_time = 0.0;
    double previous = 0.0;
    double first_roundoff = 0.0;
    long double minimum_interval = 0.0L;
    long double maximum_interval = std::numeric_limits<long double>::infinity();
    for (std::string line; std::getline(input, line);) {
        ++line_number;
        std::istringstream row(line);
        if ((row >> std::ws).eof())
            continue;

        double time, value;
        const auto location = filename + ':' + std::to_string(line_number) + ": ";
        const auto invalid_row = location + "expected exactly two finite numbers (time and response)";
        if (!read_finite(row, time))
            throw std::runtime_error(invalid_row);
        if (time >= cutoff)
            break;
        if (!read_finite(row, value) || !(row >> std::ws).eof())
            throw std::runtime_error(invalid_row);

        const double roundoff = printed_roundoff(time, time_digits);
        const size_t index = response.values.size();
        if (index == 0) {
            first_time = time;
            first_roundoff = roundoff;
        } else {
            const double interval = time - previous;
            if (!std::isfinite(interval) || interval <= 0.0)
                throw std::runtime_error(location + "response times must be finite and strictly increasing");
            if (index == 1)
                response.interval = interval;

            // Each elapsed timestamp constrains the same timestep. Its
            // uncertainty includes rounding at the first and current rows.
            const long double elapsed = static_cast<long double>(time) - first_time;
            const long double error = static_cast<long double>(roundoff) + first_roundoff;
            minimum_interval = std::max(minimum_interval, (elapsed - error) / index);
            maximum_interval = std::min(maximum_interval, (elapsed + error) / index);
            if (minimum_interval > maximum_interval)
                throw std::runtime_error(location + "response times must be evenly spaced");
        }
        previous = time;
        response.values.push_back(value);
    }
    if (input.bad())
        throw std::runtime_error("could not read response file '" + filename + "'");
    return response;
}

} // namespace mbspec
