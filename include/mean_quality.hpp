#ifndef CHARON_MEAN_QUALITY_H
#define CHARON_MEAN_QUALITY_H

#pragma once

#include <cmath>
#include <cstddef>

#include <seqan3/alphabet/quality/phred_base.hpp>

/**
 * @brief Mean quality of a read, or of a read pair over the bases of both reads
 *
 * The phred score of the mean base error probability, Q = -10 log10(mean(10^(-q/10))),
 * as reported by Dorado and NanoPlot. This is not the arithmetic mean of the phred scores,
 * which is much higher for a read with a mix of good and bad bases (half Q30 and half Q5
 * bases give 8.0, not 17.5). Returns 0 when there are no qualities.
 */
template<typename... record_types>
float mean_phred_quality(const record_types&... records) {
    double error_sum = 0.0;
    std::size_t count = 0;
    auto add = [&](const auto& record) {
        for (auto && quality : record.base_qualities()) {
            error_sum += std::pow(10.0, -seqan3::to_phred(quality) / 10.0);
            ++count;
        }
    };
    (add(records), ...);
    if (count == 0)
        return 0.0f;
    return static_cast<float>(-10.0 * std::log10(error_sum / static_cast<double>(count)));
}

#endif // CHARON_MEAN_QUALITY_H
