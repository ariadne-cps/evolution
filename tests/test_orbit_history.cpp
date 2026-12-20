/***************************************************************************
 *            test_orbit_history.cpp
 *
 *  Copyright  2026  Luca Geretti
 *
 ****************************************************************************/

/*
 *  This file is part of Ariadne Evolution.
 *
 *  Ariadne Evolution is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  Ariadne Evolution is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Evolution. If not, see <https://www.gnu.org/licenses/>.
 */

/** @file tests/test_orbit_history.cpp
 *  @brief Structural traversal, ownership and recombination regressions.
 */

// The history handle must be usable without a concrete evolver header.
#include <memory>
#include <utility>
#include <vector>

#include "evolution/evolver_interface.hpp"
#include "evolution/orbit_history.hpp"
#include "logging/test_runner.hpp"

#include "ariadne-testing.hpp"

using namespace Ariadne;

namespace {

using History = EvolutionHistory<int, int>;
using Trajectory = EvolutionTrajectory<int, int>;

// The publication contract must reject the old same-type result even if
// it is copyable and otherwise has a valid commit member.
template<class W, class R, class S>
concept CanPublishEvolutionStep = requires(EvolutionHistory<W, R>& history,
                                           std::vector<EvolutionCheckpointId>& order,
                                           EvolutionCheckpointId id, S&& result) {
    publish_evolution_step(history, order, id, std::move(result), false);
};

struct LegacyResult {
    std::vector<int> successors;
    LegacyResult commit(const std::vector<EvolutionCheckpointId>&) && {
        return std::move(*this);
    }
};
static_assert(!CanPublishEvolutionStep<int, LegacyResult, LegacyResult>);

struct TreeRun {
    Semantics semantics = Semantics::UPPER;
    History history;
    TimeDomainType time_domain_type() const { return TimeDomainType::CONTINUOUS; }
};

struct SharedRun {
    Semantics semantics = Semantics::LOWER;
    std::shared_ptr<const History> history;
    TimeDomainType time_domain_type() const { return TimeDomainType::DISCRETE; }
};

struct ForestRun {
    EvolutionForest<int, int> forest;
    Semantics semantics() const { return Semantics::NONE; }
    TimeDomainType time_domain_type() const { return TimeDomainType::DISCRETE; }
};

Trajectory seed(int value, bool retired = false) {
    Trajectory trajectory;
    trajectory.entries.push_back({value, std::nullopt, std::nullopt});
    if (retired)
        trajectory.retired_entries.push_back(0u);
    return trajectory;
}

} // namespace

class TestOrbitHistory : public Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;

    void test_transient_successors_transfer_unique_payloads() {
        // A noncopyable work payload makes any accidental numerical copy
        // in the new publisher a compile-time error.
        using Work = std::unique_ptr<int>;
        struct Committed {
            std::vector<EvolutionCheckpointId> successors;
        };
        struct Transient {
            std::vector<Work> successors;
            Committed commit(const std::vector<EvolutionCheckpointId>& ids) && {
                if (ids.size() != successors.size())
                    throw std::logic_error("Unexpected successor count");
                for (const auto& work: successors)
                    if (work)
                        throw std::logic_error("Successor work was not transferred");
                return {ids};
            }
        };
        static_assert(CanPublishEvolutionStep<Work, Committed, Transient>);
        EvolutionHistory<Work, Committed> history;
        EvolutionTrajectory<Work, Committed> initial;
        initial.entries.push_back({std::make_unique<int>(0), std::nullopt, std::nullopt});
        EvolutionTrajectoryMetadata metadata;
        metadata.pending_entries = 1u;
        const auto root = history.create_root(std::move(initial), metadata);
        std::vector<EvolutionCheckpointId> order;
        const EvolutionCheckpointId root_id{root, 0u};
        Transient advance;
        advance.successors.push_back(std::make_unique<int>(1));
        const auto* expected = advance.successors.front().get();
        const auto next = publish_evolution_step(history, order, root_id, std::move(advance), false);
        ARIADNE_TESTING_REQUIRE(next.size() == 1u);
        ARIADNE_TESTING_PROVE(next.front().trajectory == root);
        ARIADNE_TESTING_EXPECT_EQUAL(next.front().entry, 1u);
        ARIADNE_TESTING_PROVE(history.object(root).entries.front().result->successors == next);
        ARIADNE_TESTING_PROVE(history.object(root).entries.at(1u).work.get() == expected);
        ARIADNE_TESTING_EXPECT_EXCEPTION(publish_evolution_step(history, order, root_id, Transient{}, false));
        ARIADNE_TESTING_EXPECT_EQUAL(order.size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(history.object(root).entries.size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(history.metadata(root).pending_entries, 1u);

        Transient branch;
        branch.successors.push_back(std::make_unique<int>(2));
        branch.successors.push_back(std::make_unique<int>(3));
        const auto* first = branch.successors[0u].get();
        const auto* second = branch.successors[1u].get();
        const auto children = publish_evolution_step(history, order, next.front(), std::move(branch), true);
        ARIADNE_TESTING_REQUIRE(children.size() == 2u);
        ARIADNE_TESTING_PROVE(history.object(root).entries.at(1u).result->successors == children);
        ARIADNE_TESTING_PROVE(history.metadata(root).complete());
        ARIADNE_TESTING_EXPECT_EQUAL(history.metadata(root).pending_entries, 0u);
        for (std::size_t i = 0u; i != children.size(); ++i) {
            const auto id = children[i];
            ARIADNE_TESTING_PROVE(history.parent(id.trajectory).value() == root);
            ARIADNE_TESTING_EXPECT_EQUAL(id.entry, 0u);
            ARIADNE_TESTING_PROVE(history.object(id.trajectory).entries.front().work.get() == (i == 0u ? first : second));
            ARIADNE_TESTING_EXPECT_EQUAL(history.metadata(id.trajectory).origin->successor, i);
            ARIADNE_TESTING_PROVE(publish_evolution_step(history, order, id, Transient{}, false).empty());
            ARIADNE_TESTING_PROVE(history.metadata(id.trajectory).complete());
        }
        ARIADNE_TESTING_PROVE(order == std::vector<EvolutionCheckpointId>({root_id, next.front(), children[0u], children[1u]}));
    }

    void test_mixed_canonical_publication_preserves_metadata_and_order() {
        using Work = std::unique_ptr<int>;
        struct Metadata : EvolutionTrajectoryMetadata {
            int policy_marker = 0;
        };
        struct Successor {
            Work work;
            int evidence;
        };
        struct Committed {
            std::vector<EvolutionCheckpointId> successors;
            std::vector<int> evidence;
        };
        struct Transient {
            std::vector<Successor> successors;
        };
        EvolutionHistory<Work, Committed, Metadata> history;
        EvolutionTrajectory<Work, Committed> initial;
        initial.entries.push_back({std::make_unique<int>(0), std::nullopt, std::nullopt});
        Metadata metadata;
        metadata.pending_entries = 1u;
        metadata.policy_marker = 17;
        const auto root = history.create_root(std::move(initial), metadata);
        const EvolutionCheckpointId root_id{root, 0u};
        Transient local;
        for (int i = 1; i <= 3; ++i)
            local.successors.push_back({std::make_unique<int>(i), 10 * i});
        const auto* first = local.successors[0u].work.get();
        const auto* second = local.successors[1u].work.get();
        const auto* third = local.successors[2u].work.get();
        std::size_t decisions = 0u;
        const auto next = EvolutionDetail::publish_canonical_step(
            history, root_id, std::move(local),
            [&](std::size_t ordinal, const Successor& successor) -> std::optional<Metadata> {
                ARIADNE_TESTING_EXPECT_EQUAL(ordinal, decisions++);
                ARIADNE_TESTING_PROVE(!history.object(root).entries.front().result);
                ARIADNE_TESTING_REQUIRE(successor.work != nullptr);
                ARIADNE_TESTING_EXPECT_EQUAL(*successor.work, static_cast<int>(ordinal + 1u));
                if (ordinal == 1u)
                    return std::nullopt;
                Metadata child;
                child.policy_marker = successor.evidence;
                return child;
            },
            [](Successor&& successor) -> Work { return std::move(successor.work); },
            [&](Transient&& result, const std::vector<EvolutionCheckpointId>& ids) -> Committed {
                ARIADNE_TESTING_PROVE(!history.object(root).entries.front().result);
                ARIADNE_TESTING_EXPECT_EQUAL(history.children(root).size(), 2u);
                ARIADNE_TESTING_EXPECT_EQUAL(history.object(root).entries.size(), 2u);
                Committed committed{ids, {}};
                for (const auto& successor: result.successors) {
                    ARIADNE_TESTING_PROVE(!successor.work);
                    committed.evidence.push_back(successor.evidence);
                }
                return committed;
            });
        ARIADNE_TESTING_REQUIRE(next.size() == 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(decisions, 3u);
        const auto children = history.children(root);
        ARIADNE_TESTING_REQUIRE(children.size() == 2u);
        ARIADNE_TESTING_PROVE(next[0u] == (EvolutionCheckpointId{children[0u], 0u}));
        ARIADNE_TESTING_PROVE(next[1u] == (EvolutionCheckpointId{root, 1u}));
        ARIADNE_TESTING_PROVE(next[2u] == (EvolutionCheckpointId{children[1u], 0u}));
        const auto& result = history.object(root).entries.front().result;
        ARIADNE_TESTING_REQUIRE(result.has_value());
        ARIADNE_TESTING_PROVE(result->successors == next);
        ARIADNE_TESTING_PROVE(result->evidence == std::vector<int>({10, 20, 30}));
        ARIADNE_TESTING_EXPECT_EQUAL(history.metadata(root).policy_marker, 17);
        ARIADNE_TESTING_EXPECT_EQUAL(history.metadata(root).pending_entries, 1u);
        ARIADNE_TESTING_PROVE(!history.metadata(root).complete());
        const auto& continuation = history.object(root).entries.at(1u);
        ARIADNE_TESTING_PROVE(continuation.work.get() == second);
        ARIADNE_TESTING_REQUIRE(continuation.origin.has_value());
        ARIADNE_TESTING_EXPECT_EQUAL(continuation.origin->entry, 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(continuation.origin->successor, 1u);
        for (std::size_t i = 0u; i != children.size(); ++i) {
            const auto child = children[i];
            const auto& child_metadata = history.metadata(child);
            ARIADNE_TESTING_EXPECT_EQUAL(child_metadata.policy_marker, i == 0u ? 10 : 30);
            ARIADNE_TESTING_EXPECT_EQUAL(child_metadata.pending_entries, 1u);
            ARIADNE_TESTING_PROVE(!child_metadata.complete());
            ARIADNE_TESTING_REQUIRE(child_metadata.origin.has_value());
            ARIADNE_TESTING_EXPECT_EQUAL(child_metadata.origin->entry, 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(child_metadata.origin->successor, i * 2u);
            ARIADNE_TESTING_PROVE(history.object(child).entries.front().work.get() == (i == 0u ? first : third));
        }
    }

    void test_publication_requires_pending_nonretired_source() {
        struct Committed {
            std::vector<EvolutionCheckpointId> successors;
        };
        struct Transient {
            std::vector<int> successors;
            Committed commit(const std::vector<EvolutionCheckpointId>& ids) && { return {ids}; }
        };
        EvolutionHistory<int, Committed> history;
        EvolutionTrajectory<int, Committed> initial;
        initial.entries.push_back({0, std::nullopt, std::nullopt});
        EvolutionTrajectoryMetadata metadata;
        const auto root = history.create_root(std::move(initial), metadata);
        const EvolutionCheckpointId root_id{root, 0u};
        std::vector<EvolutionCheckpointId> order;
        // An unregistered checkpoint cannot underflow the pending count.
        ARIADNE_TESTING_EXPECT_EXCEPTION(
            publish_evolution_step(history, order, root_id, Transient{{1}}, false));
        ARIADNE_TESTING_PROVE(order.empty());
        ARIADNE_TESTING_EXPECT_EQUAL(history.object(root).entries.size(), 1u);
        ARIADNE_TESTING_PROVE(!history.object(root).entries.front().result);
        ARIADNE_TESTING_EXPECT_EQUAL(history.metadata(root).pending_entries, 0u);

        // A retired checkpoint cannot be re-executed even when another
        // checkpoint of the same trajectory is still pending.
        history.object(root).retired_entries.push_back(0u);
        history.object(root).entries.push_back({2, std::nullopt, std::nullopt});
        history.metadata(root).pending_entries = 1u;
        ARIADNE_TESTING_EXPECT_EXCEPTION(
            publish_evolution_step(history, order, root_id, Transient{{3}}, true));
        ARIADNE_TESTING_PROVE(order.empty());
        ARIADNE_TESTING_PROVE(history.children(root).empty());
        ARIADNE_TESTING_EXPECT_EQUAL(history.object(root).entries.size(), 2u);
        ARIADNE_TESTING_PROVE(!history.object(root).entries.front().result);
        ARIADNE_TESTING_EXPECT_EQUAL(history.metadata(root).pending_entries, 1u);

        const EvolutionCheckpointId pending{root, 1u};
        ARIADNE_TESTING_PROVE(publish_evolution_step(history, order, pending, Transient{}, false).empty());
        ARIADNE_TESTING_PROVE(history.metadata(root).complete());
        ARIADNE_TESTING_EXPECT_EQUAL(history.metadata(root).pending_entries, 0u);
        ARIADNE_TESTING_PROVE(order == std::vector<EvolutionCheckpointId>{pending});
        ARIADNE_TESTING_PROVE(!history.object(root).entries.front().result);
        ARIADNE_TESTING_PROVE(history.object(root).entries.at(1u).result.has_value());
    }

    void test_canonical_invariants() {
        struct Committed {
            std::vector<EvolutionCheckpointId> successors;
        };
        struct Transient {
            std::vector<int> successors;
            Committed commit(const std::vector<EvolutionCheckpointId>& ids) && { return {ids}; }
        };
        struct Run {
            Semantics semantics = Semantics::UPPER;
            EvolutionHistory<int, Committed> history;
            TimeDomainType time_domain_type() const { return TimeDomainType::DISCRETE; }
        };
        Run run;
        auto& history = run.history;
        EvolutionTrajectory<int, Committed> initial;
        initial.entries.push_back({0, std::nullopt, std::nullopt});
        EvolutionTrajectoryMetadata metadata;
        metadata.pending_entries = 1u;
        const auto root = history.create_root(std::move(initial), metadata);
        const EvolutionCheckpointId root_id{root, 0u};
        std::vector<EvolutionCheckpointId> order;
        validate_evolution_history(history);
        ARIADNE_TESTING_PROVE(!history.metadata(root).complete());
        const auto next = publish_evolution_step(history, order, root_id, Transient{{1}}, false);
        const auto children = publish_evolution_step(history, order, next.front(), Transient{
                                                                                       {2, 3}
        },
                                                     true);
        validate_evolution_history(history);
        // Local completion is independent of still-pending descendants.
        ARIADNE_TESTING_PROVE(history.metadata(root).complete());
        for (const auto id: children)
            ARIADNE_TESTING_PROVE(!history.metadata(id.trajectory).complete());

        auto& continuation = history.object(root).entries.at(1u);
        continuation.origin->successor = 1u;
        ARIADNE_TESTING_EXPECT_EXCEPTION(validate_evolution_history(history));
        continuation.origin->successor = 0u;
        auto& result = *history.object(root).entries.front().result;
        result.successors.front().entry = 99u;
        ARIADNE_TESTING_EXPECT_EXCEPTION(validate_evolution_history(history));
        result.successors.front() = next.front();
        history.metadata(root).pending_entries = 1u;
        ARIADNE_TESTING_PROVE(!history.metadata(root).complete());
        ARIADNE_TESTING_EXPECT_EXCEPTION(validate_evolution_history(history));
        history.metadata(root).pending_entries = 0u;
        ARIADNE_TESTING_PROVE(history.metadata(root).complete());
        // A falsely completed child must still be detected by the audit.
        history.metadata(children.front().trajectory).pending_entries = 0u;
        ARIADNE_TESTING_PROVE(history.metadata(children.front().trajectory).complete());
        ARIADNE_TESTING_EXPECT_EXCEPTION(validate_evolution_history(history));
        history.metadata(children.front().trajectory).pending_entries = 1u;

        // Both children retire without being committed. A replacement must
        // explicitly retain both sources while the original edges stay intact.
        for (const auto id: children) {
            history.object(id.trajectory).retired_entries.push_back(0u);
            history.metadata(id.trajectory).pending_entries = 0u;
        }
        ARIADNE_TESTING_EXPECT_EXCEPTION(validate_evolution_history(history));
        EvolutionTrajectory<int, Committed> replacement;
        replacement.entries.push_back({4, std::nullopt, std::nullopt});
        EvolutionTrajectoryMetadata replacement_metadata;
        replacement_metadata.pending_entries = 1u;
        replacement_metadata.recombined_checkpoints = children;
        const auto merged = history.add_child(root, std::move(replacement), std::move(replacement_metadata));
        validate_evolution_history(history);
        history.metadata(merged).recombined_checkpoints.push_back(root_id);
        ARIADNE_TESTING_EXPECT_EXCEPTION(validate_evolution_history(history));
        history.metadata(merged).recombined_checkpoints.pop_back();
        history.object(children.front().trajectory).retired_entries.push_back(0u);
        ARIADNE_TESTING_EXPECT_EXCEPTION(validate_evolution_history(history));
        history.object(children.front().trajectory).retired_entries.pop_back();
        // A retired replacement referring to itself has valid IDs but a cycle.
        history.object(merged).retired_entries.push_back(0u);
        history.metadata(merged).pending_entries = 0u;
        history.metadata(merged).recombined_checkpoints.push_back({merged, 0u});
        ARIADNE_TESTING_EXPECT_EXCEPTION(validate_evolution_history(history));
        history.metadata(merged).recombined_checkpoints.pop_back();
        history.object(merged).retired_entries.clear();
        history.metadata(merged).pending_entries = 1u;
        publish_evolution_step(history, order, {merged, 0u}, Transient{}, false);
        validate_evolution_history(history);
        const auto view = OrbitHistoryHandle::take(std::move(run)).genealogy();
        ARIADNE_TESTING_REQUIRE(view.has_value());
        view->validate_structure();
    }

    void test_shared_recombination_publication() {
        using Work = std::unique_ptr<int>;
        struct Committed {
            std::vector<EvolutionCheckpointId> successors;
        };
        struct Transient {
            std::vector<Work> successors;
            Committed commit(const std::vector<EvolutionCheckpointId>& ids) && { return {ids}; }
        };
        using Metadata = EvolutionTrajectoryMetadata;
        using Replacement = EvolutionDetail::EvolutionReplacement<Work, Metadata>;
        EvolutionHistory<Work, Committed> history;
        EvolutionTrajectory<Work, Committed> initial;
        initial.entries.push_back({std::make_unique<int>(0), std::nullopt, std::nullopt});
        Metadata metadata;
        metadata.pending_entries = 1u;
        const auto root = history.create_root(std::move(initial), metadata);
        std::vector<EvolutionCheckpointId> order;
        Transient branch;
        for (int i = 1; i <= 3; ++i)
            branch.successors.push_back(std::make_unique<int>(i));
        const auto sources = publish_evolution_step(history, order, {root, 0u}, std::move(branch), true);
        ARIADNE_TESTING_REQUIRE(sources.size() == 3u);
        const auto make_replacement = [](int value, std::vector<EvolutionCheckpointId> provenance) {
            Metadata meta;
            meta.recombined_checkpoints = std::move(provenance);
            return Replacement{std::make_unique<int>(value), std::move(meta)};
        };
        std::vector<Replacement> incomplete;
        incomplete.push_back(make_replacement(4, {sources[0u], sources[1u]}));
        ARIADNE_TESTING_EXPECT_EXCEPTION(EvolutionDetail::publish_recombination(history, sources, std::move(incomplete)));
        ARIADNE_TESTING_EXPECT_EQUAL(history.size(), 4u);
        validate_evolution_history(history);
        std::vector<Replacement> duplicate;
        duplicate.push_back(make_replacement(4, {sources[0u], sources[1u]}));
        ARIADNE_TESTING_EXPECT_EXCEPTION(EvolutionDetail::publish_recombination(
            history, std::vector<EvolutionCheckpointId>({sources[0u], sources[1u], sources[0u]}), std::move(duplicate)));
        validate_evolution_history(history);

        std::vector<Replacement> replacements;
        replacements.push_back(make_replacement(4, {sources[0u], sources[1u]}));
        replacements.push_back(make_replacement(5, {sources[1u], sources[2u]}));
        const auto* first = replacements.front().work.get();
        const auto next = EvolutionDetail::publish_recombination(history, sources, std::move(replacements));
        ARIADNE_TESTING_REQUIRE(next.size() == 2u);
        ARIADNE_TESTING_PROVE(history.object(root).entries.front().result->successors == sources);
        ARIADNE_TESTING_EXPECT_EQUAL(order.size(), 1u);
        for (const auto id: sources) {
            const auto& trajectory = history.object(id.trajectory);
            ARIADNE_TESTING_PROVE(!trajectory.entries.at(id.entry).result);
            ARIADNE_TESTING_PROVE(trajectory.retired_entries == std::vector<std::size_t>{id.entry});
            ARIADNE_TESTING_PROVE(history.metadata(id.trajectory).complete());
        }
        ARIADNE_TESTING_PROVE(history.object(next.front().trajectory).entries.front().work.get() == first);
        for (const auto id: next) {
            ARIADNE_TESTING_PROVE(history.parent(id.trajectory) == std::optional<DerivationTreeNodeId>(root));
            ARIADNE_TESTING_PROVE(!history.metadata(id.trajectory).origin);
            ARIADNE_TESTING_EXPECT_EQUAL(history.metadata(id.trajectory).pending_entries, 1u);
        }
        validate_evolution_history(history);
        // Repeated replacement retains the previous replacement identities.
        std::vector<Replacement> again;
        again.push_back(make_replacement(6, next));
        const auto last = EvolutionDetail::publish_recombination(history, next, std::move(again));
        ARIADNE_TESTING_REQUIRE(last.size() == 1u);
        ARIADNE_TESTING_PROVE(history.metadata(last.front().trajectory).recombined_checkpoints == next);
        validate_evolution_history(history);
        publish_evolution_step(history, order, last.front(), Transient{}, false);
        validate_evolution_history(history);
    }

    void test_branching_and_replacement() {
        TreeRun run;
        auto initial = seed(0);
        initial.entries[0u].result = 10;
        initial.entries.push_back({
            1, EvolutionEntryOrigin{0u, 2u},
            11
        });
        const auto root = run.history.create_root(std::move(initial), EvolutionTrajectoryMetadata{});
        EvolutionTrajectoryMetadata left_meta, right_meta;
        left_meta.origin = EvolutionEntryOrigin{1u, 0u};
        right_meta.origin = EvolutionEntryOrigin{1u, 1u};
        const auto left = run.history.add_child(root, seed(2, true), std::move(left_meta));
        const auto right = run.history.add_child(root, seed(3, true), std::move(right_meta));
        EvolutionTrajectoryMetadata replacement_meta;
        replacement_meta.recombined_checkpoints = {
            { left, 0u},
            {right, 0u}
        };
        replacement_meta.pending_entries = 1u;
        auto replacement = seed(4);
        replacement.entries[0u].result = 12;
        replacement.entries.push_back({
            5, EvolutionEntryOrigin{0u, 0u},
            std::nullopt
        });
        const auto merged = run.history.add_child(root, std::move(replacement), std::move(replacement_meta));
        const auto root_id = GenealogyCheckpointId{
            0u, {root, 0u}
        };
        const auto continuation_id = GenealogyCheckpointId{
            0u, {root, 1u}
        };
        const auto left_id = GenealogyCheckpointId{
            0u, {left, 0u}
        };
        const auto right_id = GenealogyCheckpointId{
            0u, {right, 0u}
        };
        const auto merged_id = GenealogyCheckpointId{
            0u, {merged, 0u}
        };
        const auto pending_id = GenealogyCheckpointId{
            0u, {merged, 1u}
        };
        auto handle = OrbitHistoryHandle::take(std::move(run));
        const auto view = handle.genealogy();
        ARIADNE_TESTING_REQUIRE(view.has_value());
        const auto native = handle.get<TreeRun>();
        ARIADNE_TESTING_REQUIRE(native != nullptr);
        handle = OrbitHistoryHandle{};
        ARIADNE_TESTING_PROVE(!handle.genealogy().has_value());
        ARIADNE_TESTING_PROVE(view->semantics() == Semantics::UPPER);
        ARIADNE_TESTING_PROVE(view->time_domain_type() == TimeDomainType::CONTINUOUS);
        const auto roots = view->roots();
        ARIADNE_TESTING_REQUIRE(roots.size() == 1u);
        ARIADNE_TESTING_PROVE(roots.front() == root_id);
        ARIADNE_TESTING_PROVE(view->predecessors(root_id).empty());
        const auto continuation = view->predecessors(continuation_id);
        ARIADNE_TESTING_REQUIRE(continuation.size() == 1u);
        ARIADNE_TESTING_PROVE(continuation.front().source == root_id);
        ARIADNE_TESTING_PROVE(continuation.front().kind == GenealogyEdgeKind::CONTINUATION);
        ARIADNE_TESTING_PROVE(continuation.front().operation == GenealogyOperation::UNKNOWN);
        ARIADNE_TESTING_PROVE(continuation.front().successor_ordinal == 2u);
        const auto branches = view->successors(continuation_id);
        ARIADNE_TESTING_REQUIRE(branches.size() == 2u);
        ARIADNE_TESTING_PROVE(branches[0u].target == left_id && branches[1u].target == right_id);
        ARIADNE_TESTING_PROVE(branches[0u].kind == GenealogyEdgeKind::BRANCH);
        ARIADNE_TESTING_PROVE(branches[1u].successor_ordinal == 1u);
        const auto sources = view->predecessors(merged_id);
        ARIADNE_TESTING_REQUIRE(sources.size() == 2u);
        ARIADNE_TESTING_PROVE(sources[0u].source == left_id && sources[1u].source == right_id);
        ARIADNE_TESTING_PROVE(sources[0u].kind == GenealogyEdgeKind::RECOMBINATION);
        ARIADNE_TESTING_PROVE(sources[0u].operation == GenealogyOperation::RECOMBINATION);
        ARIADNE_TESTING_PROVE(sources[1u].operation == GenealogyOperation::RECOMBINATION);
        ARIADNE_TESTING_PROVE(!sources[0u].successor_ordinal.has_value());
        ARIADNE_TESTING_PROVE(view->successors(left_id) == std::vector<GenealogyEdge>{sources[0u]});
        ARIADNE_TESTING_PROVE(view->successors(right_id) == std::vector<GenealogyEdge>{sources[1u]});
        const auto next = view->predecessors(pending_id);
        ARIADNE_TESTING_REQUIRE(next.size() == 1u);
        ARIADNE_TESTING_PROVE(next.front().source == merged_id);
        ARIADNE_TESTING_PROVE(view->checkpoint(merged_id).status == GenealogyCheckpointStatus::COMMITTED);
        ARIADNE_TESTING_PROVE(view->checkpoint(left_id).status == GenealogyCheckpointStatus::RETIRED);
        ARIADNE_TESTING_PROVE(view->checkpoint(pending_id).status == GenealogyCheckpointStatus::PENDING);
        ARIADNE_TESTING_PROVE(!view->local_result(left_id).has_value());
        ARIADNE_TESTING_PROVE(!view->local_result(pending_id).has_value());
        std::size_t checkpoints = 0u, edges = 0u;
        view->visit_checkpoints([&](const GenealogyCheckpoint& checkpoint) {
            ARIADNE_TESTING_PROVE(view->contains(checkpoint.id));
            ++checkpoints;
        });
        view->visit_edges([&](const GenealogyEdge& edge) {
            ARIADNE_TESTING_PROVE(view->contains(edge.source) && view->contains(edge.target));
            ++edges;
        });
        ARIADNE_TESTING_EXPECT_EQUAL(checkpoints, 6u);
        ARIADNE_TESTING_EXPECT_EQUAL(edges, 6u);
        const auto invalid = GenealogyCheckpointId{
            0u, {root, 99u}
        };
        ARIADNE_TESTING_PROVE(!view->contains(invalid));
        ARIADNE_TESTING_EXPECT_EXCEPTION(view->checkpoint(invalid));
        ARIADNE_TESTING_EXPECT_EXCEPTION(view->successors(invalid));
    }

    void test_native_observation_lifetime() {
        TreeRun run;
        auto initial = seed(7);
        initial.entries.front().result = 42;
        const auto root = run.history.create_root(std::move(initial), EvolutionTrajectoryMetadata{});
        const GenealogyCheckpointId id{
            0u, {root, 0u}
        };
        GenealogyNativeRef work, result;
        std::weak_ptr<const TreeRun> owner;
        {
            const auto handle = OrbitHistoryHandle::take(std::move(run));
            const auto native = handle.get<TreeRun>();
            owner = native;
            const auto view = handle.genealogy();
            ARIADNE_TESTING_REQUIRE(view.has_value());
            const auto observation = view->observation(id);
            ARIADNE_TESTING_PROVE(observation.state_kind == GenealogyStateKind::UNKNOWN);
            ARIADNE_TESTING_PROVE(!observation.state && !observation.clock);
            work = observation.native_checkpoint;
            ARIADNE_TESTING_PROVE(work.get<int>().get() == &native->history.object(root).entries.front().work);
            const auto local = view->local_result(id);
            ARIADNE_TESTING_REQUIRE(local.has_value());
            ARIADNE_TESTING_PROVE(!local->successor_count.has_value());
            ARIADNE_TESTING_PROVE(local->stop_reason == GenealogyStopReason::UNKNOWN);
            ARIADNE_TESTING_PROVE(local->contributions.empty());
            result = local->native;
            ARIADNE_TESTING_PROVE(result.get<int>().get() == &*native->history.object(root).entries.front().result);
            ARIADNE_TESTING_PROVE(!result.get<double>());
            const GenealogyCheckpointId invalid{
                0u, {root, 999u}
            };
            ARIADNE_TESTING_EXPECT_EXCEPTION(view->observation(invalid));
            ARIADNE_TESTING_EXPECT_EXCEPTION(view->local_result(invalid));
        }
        ARIADNE_TESTING_PROVE(!owner.expired());
        ARIADNE_TESTING_EXPECT_EQUAL(*work.get<int>(), 7);
        ARIADNE_TESTING_EXPECT_EQUAL(*result.get<int>(), 42);
        work = GenealogyNativeRef{};
        ARIADNE_TESTING_PROVE(!owner.expired());
        result = GenealogyNativeRef{};
        ARIADNE_TESTING_PROVE(owner.expired());
    }

    void test_independent_roots_and_shared_lifetime() {
        ForestRun run;
        run.forest.roots.resize(2u);
        EvolutionTrajectoryMetadata metadata;
        metadata.pending_entries = 1u;
        for (auto& tree: run.forest.roots)
            tree.history.create_root(seed(0), metadata);
        const auto view = OrbitHistoryHandle::take(std::move(run)).genealogy();
        ARIADNE_TESTING_REQUIRE(view.has_value());
        const auto roots = view->roots();
        ARIADNE_TESTING_REQUIRE(roots.size() == 2u);
        ARIADNE_TESTING_PROVE(roots[0u] != roots[1u]);
        ARIADNE_TESTING_PROVE(view->semantics() == Semantics::NONE);
        ARIADNE_TESTING_PROVE(view->predecessors(roots[0u]).empty() && view->predecessors(roots[1u]).empty());
        const auto foreign = GenealogyCheckpointId{1u, roots[0u].native};
        ARIADNE_TESTING_PROVE(!view->contains(foreign));
        ARIADNE_TESTING_EXPECT_EXCEPTION(view->checkpoint(foreign));
        const auto empty = OrbitHistoryHandle::take(ForestRun{}).genealogy();
        ARIADNE_TESTING_REQUIRE(empty.has_value());
        ARIADNE_TESTING_PROVE(empty->roots().empty());
        const auto opaque = OrbitHistory::take(7);
        ARIADNE_TESTING_PROVE(!opaque.genealogy().has_value());
        ARIADNE_TESTING_PROVE(opaque.time_domain_type() == TimeDomainType::UNSPECIFIED);
        ARIADNE_TESTING_PROVE(opaque.semantics() == Semantics::NONE);
        const auto typed = OrbitHistory::take(TreeRun{});
        ARIADNE_TESTING_PROVE(typed.time_domain_type() == TimeDomainType::CONTINUOUS);
        ARIADNE_TESTING_PROVE(typed.semantics() == Semantics::UPPER);
        auto tree = std::make_shared<History>();
        tree->create_root(seed(9), metadata);
        auto shared = std::make_shared<const SharedRun>(SharedRun{Semantics::LOWER, tree});
        const auto shared_view = OrbitHistoryHandle::share(shared).genealogy();
        ARIADNE_TESTING_REQUIRE(shared_view.has_value());
        tree.reset();
        shared.reset();
        ARIADNE_TESTING_PROVE(shared_view->semantics() == Semantics::LOWER);
        ARIADNE_TESTING_EXPECT_EQUAL(shared_view->roots().size(), 1u);
        ARIADNE_TESTING_PROVE(!shared_view->contains(roots[0u]));
    }
};

int main(int argc, char* argv[]) {
    ARIADNE_TESTING_SUITE("test_orbit_history");
    ARIADNE_TESTING_ADD_TEST(TestOrbitHistory, test_transient_successors_transfer_unique_payloads);
    ARIADNE_TESTING_ADD_TEST(TestOrbitHistory, test_publication_requires_pending_nonretired_source);
    ARIADNE_TESTING_ADD_TEST(TestOrbitHistory, test_mixed_canonical_publication_preserves_metadata_and_order);
    ARIADNE_TESTING_ADD_TEST(TestOrbitHistory, test_canonical_invariants);
    ARIADNE_TESTING_ADD_TEST(TestOrbitHistory, test_shared_recombination_publication);
    ARIADNE_TESTING_ADD_TEST(TestOrbitHistory, test_branching_and_replacement);
    ARIADNE_TESTING_ADD_TEST(TestOrbitHistory, test_independent_roots_and_shared_lifetime);
    ARIADNE_TESTING_ADD_TEST(TestOrbitHistory, test_native_observation_lifetime);
    return Ariadne::Testing::run_logging_suite(ariadne_test_suite, argc, argv);
}
