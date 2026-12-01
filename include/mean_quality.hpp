#ifndef CHARON_MEAN_QUALITY_H
#define CHARON_MEAN_QUALITY_H

#pragma once

#include <array>
#include <cmath>
#include <cstddef>

#include <seqan3/alphabet/quality/phred_base.hpp>

/**
 * @brief Running sum of base error probabilities, for a read's mean quality
 *
 * The mean quality of a read is the phred score of the mean error probability of its
 * bases, Q = -10 log10(mean(10^(-q/10))), as reported by Dorado and NanoPlot. It is not
 * the arithmetic mean of the phred scores, which is much higher for a read with a mix of
 * good and bad bases (half Q30 and half Q5 bases give 8.0, not 17.5).
 */
class ErrorProbabilityMean {
public:
    void add(int phred) {
        sum_ += error_probability(phred);
        ++count_;
    }

    template<typename record_type>
    void add_record(const record_type& record) {
        for (auto && quality : record.base_qualities())
            add(seqan3::to_phred(quality));
    }

    // Phred score of the mean error probability, 0 when no qualities were added
    float phred() const {
        if (count_ == 0)
            return 0.0f;
        const double mean_error = sum_ / static_cast<double>(count_);
        return static_cast<float>(-10.0 * std::log10(mean_error));
    }

private:
    static double error_probability(int phred) {
        // Phred scores are small non-negative integers, so tabulate 10^(-q/10)
        static const auto table = [] {
            std::array<double, 256> t{};
            for (std::size_t q = 0; q < t.size(); ++q)
                t[q] = std::pow(10.0, -static_cast<double>(q) / 10.0);
            return t;
        }();
        if (phred < 0)
            phred = 0;
        if (phred >= static_cast<int>(table.size()))
            return std::pow(10.0, -static_cast<double>(phred) / 10.0);
        return table[phred];
    }

    double sum_{0.0};
    std::size_t count_{0};
};

/**
 * @brief Mean quality of a range of phred scores (see ErrorProbabilityMean)
 */
template<typename range_type>
float mean_quality_of_phreds(const range_type& phreds) {
    ErrorProbabilityMean mean;
    for (auto && q : phreds)
        mean.add(static_cast<int>(q));
    return mean.phred();
}

/**
 * @brief Mean quality of a record (0 for a record without qualities)
 */
template<typename record_type>
float mean_phred_quality(const record_type& record) {
    ErrorProbabilityMean mean;
    mean.add_record(record);
    return mean.phred();
}

/**
 * @brief Mean quality of a read pair, over all bases of both mates together
 */
template<typename record_type>
float mean_phred_quality(const record_type& record1, const record_type& record2) {
    ErrorProbabilityMean mean;
    mean.add_record(record1);
    mean.add_record(record2);
    return mean.phred();
}

#endif // CHARON_MEAN_QUALITY_H
