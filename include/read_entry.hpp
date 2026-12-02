#ifndef CHARON_ENTRY_H
#define CHARON_ENTRY_H

#pragma once

#include <sstream>
#include <string>
#include <limits>
#include <algorithm>
#include <bit>
#include <ankerl/unordered_dense.h>
#include <seqan3/search/dream_index/interleaved_bloom_filter.hpp>

#include <plog/Log.h>

#include <counts.hpp>
#include <input_summary.hpp>
#include <layout.hpp>
#include <classify_stats.hpp>


/// The call given to a read which a host-only index (one with only a host category) supports as not host.
/// It is not a category of the index, so it has a value of its own, next to the "no call" value.
inline constexpr uint8_t non_host_call = std::numeric_limits<uint8_t>::max() - 1;
inline const std::string non_host_name{"non_host"};

/// The outcome of calling a read against a host-only index
enum class HostOnlyCall { host, non_host, uncalled };

/// Whether a call is the host-only non_host call. Only a host-only index (a single category) makes it: with 255
/// categories, non_host_call is also the index of the last category.
inline bool is_non_host_call(const InputSummary &summary, const uint8_t call) {
    return call == non_host_call and summary.num_categories() == 1;
}

/// The name printed for a call: the category name, "non_host" for a host-only non-host call, or empty for no call
inline std::string call_name(const InputSummary &summary, const uint8_t call) {
    if (is_non_host_call(summary, call))
        return non_host_name;
    return summary.category_name(call);
}

class ReadEntry {
private:
    std::string read_id_;
    uint32_t length_;
    float mean_quality_;
    float compression_;

    uint32_t num_hashes_{0};
    // IBF hit bits for every hash, stored flat: hash i occupies words [i * bin_words_, (i + 1) * bin_words_)
    std::vector<uint64_t> bits_;
    size_t bin_words_{0};
    std::vector<uint32_t> counts_;
    std::vector<uint32_t> unique_counts_;
    std::vector<float> proportions_; // this collects over categories the proportion of all hashes which were from the given category
    std::vector<float> unique_proportions_; // this collects over categories the proportion of all hashes which were unique to the given category
    std::vector<double> probabilities_; // this collects over categories the probability of this read given the data come from that category
    uint8_t call_ = std::numeric_limits<uint8_t>::max();
    uint8_t confidence_score_ = 0;
public:
    ReadEntry() = default;

    ReadEntry(ReadEntry const &) = default;

    ReadEntry(ReadEntry &&) = default;

    ReadEntry &operator=(ReadEntry const &) = default;

    ReadEntry &operator=(ReadEntry &&) = default;

    ReadEntry(const std::string &read_id, const uint32_t &length, const float &mean_quality, const float &compression,
              const InputSummary &summary) :
            read_id_(read_id),
            length_(length),
            mean_quality_(mean_quality),
            compression_(compression),
            counts_(summary.num_categories(), 0),
            proportions_(summary.num_categories(), 0),
            unique_proportions_(summary.num_categories(), 0),
            unique_counts_(summary.num_categories(), 0),
            probabilities_(summary.num_categories(), 1) {
        PLOG_DEBUG << "Initialize entry with read_id " << read_id << " and length " << length;
        PLOG_VERBOSE << "Initializing complete for read_id " << read_id;
    }

    // Explicit destructor to ensure proper cleanup (RAII)
    ~ReadEntry() = default;

    [[nodiscard]] const std::string &read_id() const {
        return read_id_;
    }

    [[nodiscard]] const std::vector<float> &proportions() const {
        return proportions_;
    }

    [[nodiscard]] const std::vector<float> &unique_proportions() const {
        return unique_proportions_;
    }

    [[nodiscard]] const uint8_t call() const {
        return call_;
    }

    [[nodiscard]] const uint8_t confidence_score() const {
        return confidence_score_;
    }

    [[nodiscard]] uint32_t num_hashes() const {
        return num_hashes_;
    }

    [[nodiscard]] uint32_t length() const {
        return length_;
    }

    void update_entry(const auto &entry) {
        // this "entry" is a bitvector with a 1 or 0 for each bin in the ibf
        const auto &bitvector = entry.raw_data();
        if (bin_words_ == 0) {
            bin_words_ = (bitvector.size() + 63) / 64;
            bits_.reserve((length_ / 8 + 16) * bin_words_);
        }
        bits_.insert(bits_.end(), bitvector.data(), bitvector.data() + bin_words_);
        num_hashes_ += 1;
    };

    // As above, but the IBF has a balanced layout: map its technical bins back to one bit per scoring
    // group (only the part a hash belongs to is consulted for split groups).
    void update_entry(const auto &entry, const uint64_t hash, const Layout &layout) {
        if (layout.is_identity()) {
            update_entry(entry);
            return;
        }
        const uint64_t *words = entry.raw_data().data();
        if (bin_words_ == 0) {
            bin_words_ = (layout.num_groups() + 63) / 64;
            bits_.reserve((length_ / 8 + 16) * bin_words_);
        }
        const size_t base = bits_.size();
        bits_.resize(base + bin_words_, 0);
        // Only visit technical bins that were hit; a hit counts for its group if it is the part this hash maps to.
        const size_t technical_words = (layout.num_technical_bins + 63) / 64;
        for (size_t word = 0; word < technical_words; ++word) {
            uint64_t remaining = words[word];
            while (remaining) {
                const size_t technical_bin = (word << 6) + std::countr_zero(remaining);
                remaining &= remaining - 1;
                const size_t group = layout.technical_group[technical_bin];
                if (layout.technical_part[technical_bin] == Layout::part(hash, layout.num_parts[group]))
                    bits_[base + (group >> 6)] |= uint64_t{1} << (group & 63);
            }
        }
        num_hashes_ += 1;
    };

    [[nodiscard]] bool bit(const size_t hash, const size_t bin) const {
        return (bits_[hash * bin_words_ + (bin >> 6)] >> (bin & 63)) & 1u;
    }

    void get_counts(const InputSummary &summary) {
        PLOG_DEBUG << "Get max bits per category for read " << read_id_;

        // get totals in each bin
        seqan3::counting_vector<uint64_t> total_bits_per_bin(summary.num_bins, 0);
        for (size_t i = 0; i < num_hashes_; ++i) {
            for (size_t word = 0; word < bin_words_; ++word) {
                uint64_t remaining = bits_[i * bin_words_ + word];
                while (remaining) {
                    const size_t bin = (word << 6) + std::countr_zero(remaining);
                    if (bin < summary.num_bins)
                        total_bits_per_bin[bin] += 1;
                    remaining &= remaining - 1;
                }
            }
        }
        PLOG_DEBUG << "Have the following total hits per bin: " << total_bits_per_bin;

        // identify max bin per category
        std::vector<uint8_t> index_per_category(summary.num_categories(), std::numeric_limits<uint8_t>::max());
        for (auto bin = 0; bin < total_bits_per_bin.size(); ++bin) {
            const auto &bits_in_bin = total_bits_per_bin[bin];
            const auto &category = summary.bin_to_category.at(bin);
            const auto &index = summary.category_index(category);
            if (index_per_category.at(index) == std::numeric_limits<uint8_t>::max() or
                total_bits_per_bin[bin] > total_bits_per_bin[index_per_category[index]]) {
                index_per_category.at(index) = bin;
                counts_.at(index) = total_bits_per_bin[bin];
                PLOG_DEBUG << "Category " << category << " has max index " << +bin;
            }
        }

        // count hashes found in exactly one category's best bin
        for (size_t i = 0; i < num_hashes_; ++i) {
            uint8_t num_found = 0;
            uint8_t found_category = 0;
            for (auto category = 0; category < index_per_category.size(); ++category) {
                if (bit(i, index_per_category[category])) {
                    ++num_found;
                    found_category = category;
                }
            }
            if (num_found == 1) {
                unique_counts_.at(found_category) += 1;
            }
        }
        PLOG_DEBUG << "Found unique counts " << unique_counts_;

        // The per-hash, per-bin bit vectors are only needed to derive the counts above. They are by far
        // the largest part of an entry (one heap-allocated vector per hash), and entries are kept in
        // memory while the model is fitted, so release them now.
        decltype(bits_)().swap(bits_);
    };

    void get_proportions() {
        PLOG_DEBUG << "Collect proportions for read_id " << read_id_;
        const auto num_categories = proportions_.size();
        for (auto i = 0; i < num_categories; ++i) {
            proportions_.at(i) = static_cast< float >(counts_.at(i)) / static_cast< float >(num_hashes_);
            unique_proportions_.at(i) = static_cast< float >(unique_counts_.at(i)) / static_cast< float >(num_hashes_);
        }
        PLOG_DEBUG << "Found proportions " << proportions_;
        PLOG_DEBUG << "Found unique_proportions " << unique_proportions_;
        return;
    }

    void post_process(const InputSummary &summary) {
        get_counts(summary);
        get_proportions();
    }

    void call_category(const StatsModel &stats_model) {
        // We want to compare based on unique_counts_ because confidence is defined based on the difference of the
        // top 2 unique_counts_. However, we will reject the result if the probabilities do not support this ordering.
        uint8_t first_pos = 0;
        uint8_t second_pos = 1;
        if (unique_counts_.at(second_pos) > unique_counts_.at(first_pos)) {
            std::swap(first_pos, second_pos);
        }

        for (auto i = 2; i < unique_counts_.size(); ++i) {
            if (unique_counts_.at(i) > unique_counts_.at(second_pos)) {
                second_pos = i;
                if (unique_counts_.at(second_pos) > unique_counts_.at(first_pos)) {
                    std::swap(first_pos, second_pos);
                }
            }
        }

        auto raw_confidence = unique_counts_.at(first_pos) - unique_counts_.at(second_pos);
        if (raw_confidence > std::numeric_limits<uint8_t>::max())
            confidence_score_ = std::numeric_limits<uint8_t>::max();
        else
            confidence_score_ = static_cast<uint8_t>(raw_confidence);

        if (mean_quality_ < stats_model.min_quality()) {
            return;
        }

        if (length_ < stats_model.min_length()) {
            return;
        }

        if (compression_ < stats_model.min_compression()) {
            return;
        }

        if (probabilities_.at(second_pos) == 0 and probabilities_.at(first_pos) > 0) {
            call_ = first_pos;
        } else {
            if (confidence_score_ > stats_model.confidence_threshold() and
                probabilities_.at(first_pos) > probabilities_.at(second_pos))
                call_ = first_pos;
        }

        const auto &first_count = counts_.at(first_pos);
        const auto &second_count = counts_.at(second_pos);
        if (second_count > first_count or first_count - second_count < stats_model.min_num_hits()) {
            PLOG_DEBUG << read_id_ << " has first count " << +first_count << " and second count " << +second_count
                       << " which have differences less than " << +stats_model.min_num_hits();
            call_ = std::numeric_limits<uint8_t>::max(); // if we don't see at least this number of hits difference, then no call
        }

        const auto &first_prop = proportions_.at(first_pos);
        const auto &second_prop = proportions_.at(second_pos);
        if (second_prop > first_prop or first_prop - second_prop < stats_model.min_proportion_difference()) {
            PLOG_DEBUG << read_id_ << " has first proportion " << first_prop << " and second proportion " << second_prop
                       << " which have differences less than " << stats_model.min_proportion_difference();
            call_ = std::numeric_limits<uint8_t>::max(); // if we don't see at least this level of discrepancy between the proportion hitting against each database don't call
        }
    }

    void call_host(const StatsModel &stats_model, const uint8_t host_index) {
        assert(probabilities_.size() == 2);
        const uint8_t other_index = 1 - host_index;

        double host_unique_prop = unique_proportions_.at(host_index);
        double other_unique_prop = unique_proportions_.at(other_index);
        double host_prob = probabilities_.at(host_index);
        double other_prob = probabilities_.at(other_index);

        auto first_pos = host_index;
        auto second_pos = other_index;
        if (host_unique_prop < other_unique_prop) {
            first_pos = other_index;
            second_pos = host_index;
        }
        auto raw_confidence = unique_counts_.at(first_pos) - unique_counts_.at(second_pos);
        if (raw_confidence > std::numeric_limits<uint8_t>::max())
            confidence_score_ = std::numeric_limits<uint8_t>::max();
        else
            confidence_score_ = static_cast<uint8_t>(raw_confidence);
        if (confidence_score_ < stats_model.confidence_threshold()) {
            return;
        }

        if (mean_quality_ < stats_model.min_quality()) {
            return;
        }

        if (length_ < stats_model.min_length()) {
            return;
        }

        if (compression_ < stats_model.min_compression()) {
            return;
        }

        if (host_unique_prop > other_unique_prop
            and host_unique_prop - other_unique_prop > stats_model.min_proportion_difference()
            and host_prob > other_prob
            and host_prob - other_prob > stats_model.min_prob_difference()
            and std::max(host_prob * confidence_score_, static_cast<double>(confidence_score_)) >=
                stats_model.confidence_probability_threshold())
            call_ = host_index;
        else if (host_unique_prop < stats_model.host_unique_prop_lo_threshold()
                 and host_unique_prop < other_unique_prop
                 and other_unique_prop - host_unique_prop > stats_model.min_proportion_difference()
                 and host_prob < other_prob
                 and other_prob - host_prob > stats_model.min_prob_difference()
                 and std::max(other_prob * confidence_score_, static_cast<double>(confidence_score_)) >=
                     stats_model.confidence_probability_threshold()) {
            if (fails_low_complexity_guard(stats_model, compression_, other_unique_prop)) {
                PLOG_DEBUG << read_id_ << " has compression " << compression_ << " and non-host unique proportion "
                           << other_unique_prop << " so is left uncalled as low complexity";
                return;
            }
            call_ = other_index;
        }
    }

    // The low-complexity guard on the non-host call (see DehostArguments::low_complexity_compression): true when a
    // read is too repetitive, and has too few k-mers unique to the non-host category, to be called non-host
    [[nodiscard]] static bool fails_low_complexity_guard(const StatsModel &stats_model, const float compression,
                                                         const double non_host_unique_prop) {
        return compression < stats_model.low_complexity_compression()
               and non_host_unique_prop < stats_model.low_complexity_unique_prop();
    }

    // Host-only index (a single host category, no microbial category). There is nothing to compare the host against,
    // so both calls are made from the host category alone, as the host-only analogue of the two branches of call_host
    // (the missing category has probability 1 - host_prob):
    //  - host when the model supports the read coming from the host distribution and it has enough host-unique hits;
    //  - non_host when the read has almost no host-unique hits (below host_unique_prop_lo_threshold) and the model
    //    supports it not coming from the host. Confidence (the number of host-unique hits) is not required here, as a
    //    non-host read is expected to have none;
    //  - otherwise the read is left uncalled, e.g. a short read which looks like host but has too few host-unique hits
    //    to be called host. Like the uncalled reads of a full index, these are not extracted as non_host.
    // Reads below the quality, length and compression thresholds are left uncalled.
    [[nodiscard]] static HostOnlyCall host_only_decision(const StatsModel &stats_model, const double host_unique_prop,
                                                         const double host_prob, const uint8_t confidence,
                                                         const float mean_quality, const uint32_t length,
                                                         const float compression) {
        if (mean_quality < stats_model.min_quality() or length < stats_model.min_length()
            or compression < stats_model.min_compression())
            return HostOnlyCall::uncalled;

        const double other_prob = 1 - host_prob;
        if (confidence >= stats_model.confidence_threshold()
            and host_unique_prop > stats_model.min_proportion_difference()
            and host_prob > other_prob
            and host_prob - other_prob > stats_model.min_prob_difference()
            and std::max(host_prob * confidence, static_cast<double>(confidence)) >=
                stats_model.confidence_probability_threshold())
            return HostOnlyCall::host;

        if (host_unique_prop < stats_model.host_unique_prop_lo_threshold()
            and other_prob > host_prob
            and other_prob - host_prob > stats_model.min_prob_difference())
            return HostOnlyCall::non_host;

        return HostOnlyCall::uncalled;
    }

    void call_host_only(const StatsModel &stats_model, const uint8_t host_index) {
        assert(probabilities_.size() == 1);

        const auto raw_confidence = unique_counts_.at(host_index);
        if (raw_confidence > std::numeric_limits<uint8_t>::max())
            confidence_score_ = std::numeric_limits<uint8_t>::max();
        else
            confidence_score_ = static_cast<uint8_t>(raw_confidence);

        switch (host_only_decision(stats_model, unique_proportions_.at(host_index), probabilities_.at(host_index),
                                   confidence_score_, mean_quality_, length_, compression_)) {
            case HostOnlyCall::host:
                call_ = host_index;
                break;
            case HostOnlyCall::non_host:
                call_ = non_host_call;
                break;
            case HostOnlyCall::uncalled:
                break;
        }
    }

    void apply_model(const StatsModel &stats_model) {
        for (auto i = 0; i < unique_proportions_.size(); ++i) {
            const auto &read_proportion = unique_proportions_.at(i);
            const auto result_pair = stats_model.classify(i, read_proportion);
            PLOG_DEBUG << "Pos " << +i << " has read proportion " << read_proportion << " yielding probs "
                       << result_pair.pos << " and " << result_pair.neg << " for read " << read_id_;
            probabilities_.at(i) *= result_pair.pos;
        }
    }

    void classify(const StatsModel &stats_model) {
        PLOG_DEBUG << "Classify read " << read_id_;
        apply_model(stats_model);
        call_category(stats_model);
    }

    void dehost(const StatsModel &stats_model, const uint8_t host_index) {
        PLOG_DEBUG << "Classify read " << read_id_;
        apply_model(stats_model);
        if (probabilities_.size() == 1)
            call_host_only(stats_model, host_index);
        else
            call_host(stats_model, host_index);
    }

    void print_result(const InputSummary &summary) {
        std::cout << read_id_ << "\t" << num_hashes_ << "\t" << call_name(summary, call_) << "\t"
                  << +confidence_score_ << "\t";
        for (auto i = 0; i < summary.num_categories(); i++) {
            std::cout << summary.categories.at(i) << ":" << counts_.at(i) << ":" << probabilities_.at(i) << "\t";
        }
        /*for (auto i = 0; i < summary.num_categories(); i++) {
            for (auto j = 0; j < i; j++) {
                std::cout << summary.categories.at(i) << "_x_" << summary.categories.at(j) << ":" << counts_(i, j)
                          << "\t";
            }
        }*/
        /*for (auto i=0; i<bits_.size(); i++){
            for (auto j=0; j<bits_.at(i).size(); j++) {
                std::cout << +bits_.at(i)[j];
            }
            std::cout << "\t";
        }*/
        std::cout << '\n';
    };

    // Formats the line printed by print_assignment_result, so it can be built outside any lock.
    [[nodiscard]] std::string assignment_line(const InputSummary &summary) const {
        // mimic the kraken assignment format with tab separated columns classification status, read_id, call, length, num_hashes, details
        std::ostringstream out;
        if (call_ == std::numeric_limits<uint8_t>::max())
            out << "U" << "\t";
        else
            out << "C" << "\t";
        out.precision(6);
        out << read_id_ << "\t" << call_name(summary, call_) << "\t" << length_ << "\t" << num_hashes_ << "\t"
            << mean_quality_ << "\t" << +confidence_score_ << "\t" << compression_ << "\t";
        for (auto i = 0; i < summary.num_categories(); i++) {
            out << summary.categories.at(i) << ":" << counts_.at(i) << ":" << proportions_.at(i)
                << ":" << unique_proportions_.at(i) << ":" << probabilities_.at(i) << " ";
        }
        out << '\n';
        return out.str();
    }

    void print_assignment_result(const InputSummary &summary) const {
        std::cout << assignment_line(summary);
    };
};

/// Why a read was filtered out before it was classified
enum class FilterReason { too_short, low_quality };

/**
 * @brief The line printed for a read that was filtered out before classification (too short, or too low quality)
 *
 * Same columns as ReadEntry::assignment_line, so the table accounts for every read of the input.
 * Status is `F`; there is no call; num_hashes, confidence and compression were not computed; and the details
 * column holds the reason as `filter:too_short` or `filter:low_quality`. For a pair the length is the sum of
 * both reads.
 */
inline std::string filtered_assignment_line(const std::string &read_id, uint32_t length, float mean_quality,
                                            FilterReason reason) {
    std::ostringstream out;
    out.precision(6);
    out << "F\t" << read_id << "\t\t" << length << "\t0\t" << mean_quality << "\t0\tNA\t"
        << (reason == FilterReason::too_short ? "filter:too_short" : "filter:low_quality") << "\n";
    return out.str();
}

#endif // CHARON_ENTRY_H
