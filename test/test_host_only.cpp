#include <catch2/catch_test_macros.hpp>

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#include <unistd.h>

#include "dehost_arguments.hpp"
#include "read_entry.hpp"

namespace fs = std::filesystem;

// ─── The host-only call ──────────────────────────────────────────────────────

namespace {
StatsModel host_only_model(const DehostArguments &opt = DehostArguments{}) {
    InputSummary summary;
    summary.categories = {"human"};
    return StatsModel(opt, summary);
}

// A read which passes the quality, length and compression thresholds of the defaults
constexpr float good_quality = 30.0f;
constexpr uint32_t good_length = 1000;
constexpr float good_compression = 0.4f;
}

TEST_CASE("host-only: a read with enough host-unique hits which the model supports is called host", "[host_only]") {
    const auto model = host_only_model();
    CHECK(ReadEntry::host_only_decision(model, 0.3, 0.99, 20, good_quality, good_length, good_compression) ==
          HostOnlyCall::host);
}

TEST_CASE("host-only: a read with almost no host-unique hits which the model rejects is called non_host", "[host_only]") {
    const auto model = host_only_model();
    // no confidence is needed: a non-host read is expected to have no host-unique hits
    CHECK(ReadEntry::host_only_decision(model, 0.0, 0.001, 0, good_quality, good_length, good_compression) ==
          HostOnlyCall::non_host);
}

TEST_CASE("host-only: a read which looks like host but has too few host-unique hits is left uncalled", "[host_only]") {
    // The case that used to be extracted as non_host: short human reads with 4-6 host-unique hits
    const auto model = host_only_model();
    const uint8_t too_few = model.confidence_threshold() - 1;
    CHECK(ReadEntry::host_only_decision(model, 0.3, 1.0, too_few, good_quality, 220, good_compression) ==
          HostOnlyCall::uncalled);
}

TEST_CASE("host-only: non_host needs host-unique hits below host_unique_prop_lo_threshold", "[host_only]") {
    const auto model = host_only_model();
    const double lo = model.host_unique_prop_lo_threshold();
    CHECK(ReadEntry::host_only_decision(model, lo / 2, 0.001, 0, good_quality, good_length, good_compression) ==
          HostOnlyCall::non_host);
    CHECK(ReadEntry::host_only_decision(model, lo * 2, 0.001, 0, good_quality, good_length, good_compression) ==
          HostOnlyCall::uncalled);
}

TEST_CASE("host-only: non_host needs the model to favour not host", "[host_only]") {
    const auto model = host_only_model();
    CHECK(ReadEntry::host_only_decision(model, 0.0, 0.9, 0, good_quality, good_length, good_compression) ==
          HostOnlyCall::uncalled);
}

TEST_CASE("host-only: reads below the quality, length or compression thresholds are left uncalled", "[host_only]") {
    DehostArguments opt;
    opt.min_compression = 0.2f;
    const auto model = host_only_model(opt);
    for (const auto &[host_unique_prop, host_prob, confidence]:
            std::vector<std::tuple<double, double, uint8_t>>{{0.3, 0.99, 20}, {0.0, 0.001, 0}}) {
        CHECK(ReadEntry::host_only_decision(model, host_unique_prop, host_prob, confidence, opt.min_quality - 1,
                                            good_length, good_compression) == HostOnlyCall::uncalled);
        CHECK(ReadEntry::host_only_decision(model, host_unique_prop, host_prob, confidence, good_quality,
                                            opt.min_length - 1, good_compression) == HostOnlyCall::uncalled);
        CHECK(ReadEntry::host_only_decision(model, host_unique_prop, host_prob, confidence, good_quality,
                                            good_length, 0.1f) == HostOnlyCall::uncalled);
    }
}

// ─── The low-complexity guard on the non-host call (two-category index) ─────

namespace {
StatsModel two_category_model(const DehostArguments &opt = DehostArguments{}) {
    InputSummary summary;
    summary.categories = {"human", "microbial"};
    return StatsModel(opt, summary);
}
}

TEST_CASE("low-complexity guard: a repetitive read with few non-host-unique k-mers is not called non-host", "[low_complexity]") {
    const auto model = two_category_model();
    // e.g. the AT-rich (GC ~3%) multi-kb human reads at chr11:8.65 Mb: compression ~0.2, microbial unique share ~0.15
    CHECK(ReadEntry::fails_low_complexity_guard(model, model.low_complexity_compression() - 0.05f,
                                                model.low_complexity_unique_prop() / 2));
}

TEST_CASE("low-complexity guard: a repetitive read with many non-host-unique k-mers can be called non-host", "[low_complexity]") {
    const auto model = two_category_model();
    // e.g. an AT-rich genome in the index, such as Plasmodium
    CHECK_FALSE(ReadEntry::fails_low_complexity_guard(model, model.low_complexity_compression() - 0.05f,
                                                      model.low_complexity_unique_prop() + 0.1));
}

TEST_CASE("low-complexity guard: a complex read is not affected by its non-host-unique share", "[low_complexity]") {
    const auto model = two_category_model();
    CHECK_FALSE(ReadEntry::fails_low_complexity_guard(model, good_compression, 0.0));
}

TEST_CASE("low-complexity guard: a compression threshold of 0 turns the guard off", "[low_complexity]") {
    DehostArguments opt;
    opt.low_complexity_compression = 0;
    const auto model = two_category_model(opt);
    CHECK_FALSE(ReadEntry::fails_low_complexity_guard(model, 0.01f, 0.0));
}

TEST_CASE("the non_host call has its own name and is not a category", "[host_only]") {
    InputSummary summary;
    summary.categories = {"human"};
    CHECK(call_name(summary, 0) == "human");
    CHECK(call_name(summary, non_host_call) == "non_host");
    CHECK(call_name(summary, std::numeric_limits<uint8_t>::max()).empty());
}

TEST_CASE("with 255 categories the last category keeps its name", "[host_only]") {
    // non_host_call is also the index of the last category of a 255-category index
    InputSummary summary;
    for (int i = 0; i < 255; ++i)
        summary.categories.push_back("category" + std::to_string(i));
    REQUIRE(summary.num_categories() == 255);
    CHECK(non_host_call == 254);
    CHECK_FALSE(is_non_host_call(summary, non_host_call));
    CHECK(call_name(summary, non_host_call) == "category254");
}

// ─── charon dehost with a host-only index ────────────────────────────────────

namespace {
struct Run {
    int exit_code;
    std::string output;
};

Run run(const std::string &command) {
    Run result{-1, {}};
    FILE *pipe = popen((command + " 2>&1").c_str(), "r");
    if (!pipe)
        return result;
    char buffer[512];
    while (fgets(buffer, sizeof(buffer), pipe))
        result.output += buffer;
    const int status = pclose(pipe);
    result.exit_code = WEXITSTATUS(status);
    return result;
}

std::string random_sequence(std::mt19937 &rng, size_t length) {
    static constexpr char bases[] = "ACGT";
    std::uniform_int_distribution<int> base(0, 3);
    std::string sequence(length, 'A');
    for (auto &c: sequence)
        c = bases[base(rng)];
    return sequence;
}

/// read id -> (status, call) from a charon .out
std::map<std::string, std::pair<std::string, std::string>> read_report(const fs::path &path) {
    std::map<std::string, std::pair<std::string, std::string>> report;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::stringstream ss(line);
        std::string status, id, call;
        std::getline(ss, status, '\t');
        std::getline(ss, id, '\t');
        std::getline(ss, call, '\t');
        report[id] = {status, call};
    }
    return report;
}

std::set<std::string> fastq_ids(const fs::path &gz) {
    std::set<std::string> ids;
    if (!fs::exists(gz))
        return ids;
    const auto out = run("gzip -dc '" + gz.string() + "'").output;
    std::stringstream ss(out);
    std::string line;
    for (size_t i = 0; std::getline(ss, line); ++i)
        if (i % 4 == 0)
            ids.insert(line.substr(1, line.find(' ') - 1));
    return ids;
}

std::set<std::string> ids_with(const std::map<std::string, std::pair<std::string, std::string>> &report,
                               const std::string &status, const std::string &call) {
    std::set<std::string> ids;
    for (const auto &[id, status_call]: report)
        if (status_call.first == status and status_call.second == call)
            ids.insert(id);
    return ids;
}

size_t count_kind(const std::set<std::string> &ids, const std::string &kind) {
    size_t n = 0;
    for (const auto &id: ids)
        if (id.ends_with(kind))
            ++n;
    return n;
}
}

TEST_CASE("dehost with a host-only index extracts only the reads called non_host", "[host_only][dehost]") {
    const fs::path dir = fs::temp_directory_path() / ("charon_test_host_only_" + std::to_string(::getpid()));
    fs::remove_all(dir);
    fs::create_directories(dir);

    std::mt19937 rng(42);
    std::vector<std::string> hosts;
    std::ofstream tab(dir / "host_only.tab");
    for (int i = 0; i < 2; ++i) {
        hosts.push_back(random_sequence(rng, 200'000));
        const auto fasta = dir / ("host" + std::to_string(i) + ".fa");
        std::ofstream(fasta) << ">host" << i << "\n" << hosts.back() << "\n";
        tab << fasta.string() << "\thuman\n";
    }
    tab.close();

    // Four kinds of read, the kind is the end of the read id:
    //  _host:  1000 bp of host                                 -> called human
    //  _other: 1000 bp of random sequence                      -> called non_host
    //  _weak:  250 bp, of which 60 bp host (a few host hits)   -> left uncalled
    //  _lowq:  1000 bp of random sequence, quality 4           -> filtered (F)
    const size_t per_kind = 200;
    {
        std::ofstream fq(dir / "reads.fq");
        std::uniform_int_distribution<size_t> host_choice(0, hosts.size() - 1);
        auto host_piece = [&](size_t length) {
            const auto &host = hosts[host_choice(rng)];
            const auto start = std::uniform_int_distribution<size_t>(0, host.size() - length)(rng);
            return host.substr(start, length);
        };
        for (size_t i = 0; i < per_kind; ++i) {
            for (const std::string kind: {"host", "other", "weak", "lowq"}) {
                std::string sequence;
                if (kind == "host")
                    sequence = host_piece(1000);
                else if (kind == "weak")
                    sequence = host_piece(60) + random_sequence(rng, 190);
                else
                    sequence = random_sequence(rng, 1000);
                const char quality = kind == "lowq" ? '%' : 'I';
                fq << "@r" << i << "_" << kind << "\n" << sequence << "\n+\n" << std::string(sequence.size(), quality)
                   << "\n";
            }
        }
    }

    const std::string charon = CHARON_BIN;
    auto index = run(charon + " index --profile nanopore -t 2 --log '" + (dir / "index.log").string() + "' -p '" +
                     (dir / "host_only").string() + "' '" + (dir / "host_only.tab").string() + "'");
    REQUIRE(index.exit_code == 0);

    const std::string dehost = charon + " dehost --db '" + (dir / "host_only.idx").string() + "' '" +
                               (dir / "reads.fq").string() + "' -t 2 --num_reads_to_fit 100 --extract all";

    SECTION("by default, uncalled reads are not extracted") {
        auto result = run(dehost + " --prefix '" + (dir / "default").string() + "' --log '" +
                          (dir / "default.log").string() + "' > '" + (dir / "default.out").string() + "'");
        REQUIRE(result.exit_code == 0);
        const auto report = read_report(dir / "default.out");
        REQUIRE(report.size() == 4 * per_kind);

        const auto human = ids_with(report, "C", "human");
        const auto non_host = ids_with(report, "C", "non_host");
        const auto uncalled = ids_with(report, "U", "");
        CHECK(count_kind(human, "_host") == per_kind);
        CHECK(count_kind(non_host, "_other") == per_kind);
        CHECK(count_kind(non_host, "_weak") == 0);
        CHECK(count_kind(uncalled, "_weak") >= per_kind * 9 / 10);
        for (const auto &[id, status_call]: report)
            if (id.ends_with("_lowq"))
                CHECK(status_call.first == "F");

        CHECK(fastq_ids(dir / "default_non_host.fq.gz") == non_host);
        CHECK(fastq_ids(dir / "default_human.fq.gz") == human);
    }

    SECTION("with --keep-uncalled, uncalled reads are extracted as non_host too") {
        auto result = run(dehost + " --keep-uncalled --prefix '" + (dir / "keep").string() + "' --log '" +
                          (dir / "keep.log").string() + "' > '" + (dir / "keep.out").string() + "'");
        REQUIRE(result.exit_code == 0);
        const auto report = read_report(dir / "keep.out");
        auto kept = ids_with(report, "C", "non_host");
        const auto uncalled = ids_with(report, "U", "");
        REQUIRE(!uncalled.empty());
        kept.insert(uncalled.begin(), uncalled.end());

        const auto extracted = fastq_ids(dir / "keep_non_host.fq.gz");
        CHECK(extracted == kept);
        CHECK(count_kind(extracted, "_lowq") == 0);  // filtered reads are never extracted
    }

    fs::remove_all(dir);
}
