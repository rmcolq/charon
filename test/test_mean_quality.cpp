#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <vector>

#include <seqan3/alphabet/quality/phred94.hpp>

#include "mean_quality.hpp"

using Catch::Matchers::WithinAbs;

namespace {
// Stands in for a seqan3 record: mean_phred_quality only reads base_qualities()
struct FakeRecord {
    std::vector<seqan3::phred94> qualities;
    const std::vector<seqan3::phred94>& base_qualities() const { return qualities; }
};

FakeRecord record_of(const std::vector<int>& phreds) {
    FakeRecord record;
    for (int q : phreds)
        record.qualities.push_back(seqan3::phred94{}.assign_phred(q));
    return record;
}
}

TEST_CASE("mean quality is the phred score of the mean error probability", "[mean_quality]") {
    // Half Q30 and half Q5 bases: the arithmetic mean would be 17.5
    const auto record = record_of({30, 30, 5, 5});
    REQUIRE_THAT(mean_phred_quality(record), WithinAbs(8.0, 0.01));
    REQUIRE_THAT(mean_quality_of_phreds(std::vector<int>{30, 5}), WithinAbs(8.0, 0.01));
}

TEST_CASE("a read of uniform quality Q has mean quality Q", "[mean_quality]") {
    for (int q : {0, 7, 10, 15, 20, 40, 93})
        REQUIRE_THAT(mean_phred_quality(record_of(std::vector<int>(50, q))), WithinAbs(q, 1e-4));
}

TEST_CASE("a read without qualities has mean quality 0", "[mean_quality]") {
    REQUIRE(mean_phred_quality(FakeRecord{}) == 0.0f);
}

TEST_CASE("a pair's mean quality is over the bases of both reads", "[mean_quality]") {
    const auto mate1 = record_of({30, 30, 30});
    const auto mate2 = record_of({5});
    const float pair = mean_phred_quality(mate1, mate2);
    // the same as one read holding all four bases
    REQUIRE_THAT(pair, WithinAbs(mean_quality_of_phreds(std::vector<int>{30, 30, 30, 5}), 1e-5));
    REQUIRE_THAT(pair, WithinAbs(10.98, 0.01));
    // not the length-weighted mean of the two reads' mean qualities (23.75)
    const float weighted = (3 * mean_phred_quality(mate1) + 1 * mean_phred_quality(mate2)) / 4.0f;
    REQUIRE(pair < weighted - 10.0f);
}
