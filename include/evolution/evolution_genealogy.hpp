/***************************************************************************
 *            evolution/evolution_genealogy.hpp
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

/** @file evolution/evolution_genealogy.hpp
 *  @brief Read-only structural traversal of native evolution genealogies.
 */

#ifndef ARIADNE_EVOLUTION_GENEALOGY_HPP
#define ARIADNE_EVOLUTION_GENEALOGY_HPP

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "evolution/evolution_history.hpp"
#include "evolution/genealogy_observation.hpp"
#include "evolution/genealogy_operation.hpp"
#include "evolution/time_domain_type.hpp"

namespace Ariadne {

enum class Semantics : std::uint8_t;

/** @brief A native checkpoint qualified by its independent physical tree.
 *  @details The native node identifier also checks the tree's ownership.
 *  These are in-process identities, not persistent or physical-time indices.
 */
struct GenealogyCheckpointId {
    std::size_t root_index;
    EvolutionCheckpointId native;
    friend bool operator==(const GenealogyCheckpointId&, const GenealogyCheckpointId&) = default;
};

/** @brief Local processing status, not a physical termination or proof status. */
enum class GenealogyCheckpointStatus : std::uint8_t { PENDING,
                                                      COMMITTED,
                                                      RETIRED };

/** @brief The recorded computational relationship between two checkpoints. */
enum class GenealogyEdgeKind : std::uint8_t { CONTINUATION,
                                              BRANCH,
                                              RECOMBINATION };

/** @brief One directed provenance edge; recombination has no successor ordinal. */
struct GenealogyEdge {
    GenealogyCheckpointId source;
    GenealogyCheckpointId target;
    GenealogyEdgeKind kind;
    std::optional<std::size_t> successor_ordinal;
    GenealogyOperation operation = GenealogyOperation::UNKNOWN; //!< Native meaning; independent of structural kind.
    friend bool operator==(const GenealogyEdge&, const GenealogyEdge&) = default;
};

/** @brief Structural description of a checkpoint, without copying its numerical payload. */
struct GenealogyCheckpoint {
    GenealogyCheckpointId id;
    GenealogyCheckpointStatus status;
    std::vector<GenealogyEdge> incoming;
};

/** @brief Owning, type-erased, immutable view of an actual native genealogy.
 *  @details The view keeps the run alive. Its only persistent auxiliary storage
 *  is a small dispatch record per physical tree, not per checkpoint or edge.
 *  Iteration is structural (tree preorder, then entry creation order), not
 *  chronological, publication or topological order. In particular a replacement
 *  can depend on sources in other trajectories. No physical continuation,
 *  existence, coverage or witness compatibility is implied by an edge.
 */
class EvolutionGenealogyView {
  public:
    using Visitor = std::function<void(const GenealogyCheckpoint&)>;
    using EdgeVisitor = std::function<void(const GenealogyEdge&)>;

    Semantics semantics() const noexcept { return _semantics; }
    TimeDomainType time_domain_type() const noexcept { return _time_domain; }

    /** @brief Physical root checkpoints, in original forest order. */
    std::vector<GenealogyCheckpointId> roots() const {
        std::vector<GenealogyCheckpointId> result;
        for (std::size_t i = 0u; i != _trees.size(); ++i) {
            const auto& tree = _trees[i];
            if (const auto root = tree.root(tree.address))
                result.push_back({
                    i, {*root, 0u}
                });
        }
        return result;
    }

    /** @brief Check both the forest index and the native checkpoint identity. */
    bool contains(GenealogyCheckpointId id) const {
        return id.root_index < _trees.size() &&
               _trees[id.root_index].contains(_trees[id.root_index].address, id.native);
    }

    /** @brief Inspect a checkpoint; invalid or foreign identities throw out_of_range. */
    GenealogyCheckpoint checkpoint(GenealogyCheckpointId id) const {
        const auto& tree = _trees.at(id.root_index);
        return tree.describe(tree.address, id);
    }

    /** @brief Read native state and clock, without projecting the Orbit.
     *  @details Custom work without an adapter still exposes its native object.
     */
    GenealogyObservation observation(GenealogyCheckpointId id) const {
        const auto& tree = _trees.at(id.root_index);
        return tree.observe(tree.address, id.native, _owner);
    }

    /** @brief Inspect a committed local result; pending/retired entries have none. */
    std::optional<GenealogyLocalResult> local_result(GenealogyCheckpointId id) const {
        const auto& tree = _trees.at(id.root_index);
        return tree.local_result(tree.address, id.native, _owner, _time_domain);
    }

    /** @brief Incoming derivations or exact replacement provenance. */
    std::vector<GenealogyEdge> predecessors(GenealogyCheckpointId id) const {
        return checkpoint(id).incoming;
    }

    /** @brief Visit every stored checkpoint once, including retired and pending entries. */
    void visit_checkpoints(const Visitor& visitor) const {
        for (std::size_t i = 0u; i != _trees.size(); ++i) {
            const auto& tree = _trees[i];
            tree.visit(tree.address, i, visitor);
        }
    }

    /** @brief Visit every recorded edge once, without building an adjacency index. */
    void visit_edges(const EdgeVisitor& visitor) const {
        visit_checkpoints([&](const GenealogyCheckpoint& entry) {
            for (const auto& edge: entry.incoming)
                visitor(edge);
        });
    }

    /** @brief Outgoing derivation and replacement edges.
     *  @details Searches the owning tree, including cross-trajectory replacement
     *  references. For whole-graph traversal prefer visit_edges to repeated
     *  successor queries. No reverse index is allocated or cached.
     */
    std::vector<GenealogyEdge> successors(GenealogyCheckpointId id) const {
        if (!contains(id))
            throw std::out_of_range("Invalid or foreign genealogy checkpoint");
        std::vector<GenealogyEdge> result;
        const auto& tree = _trees[id.root_index];
        tree.visit(tree.address, id.root_index, [&](const GenealogyCheckpoint& entry) {
            for (const auto& edge: entry.incoming)
                if (edge.source == id)
                    result.push_back(edge);
        });
        return result;
    }

    /** @brief Audit the native canonical histories without projecting their Orbit.
     *  @details Throws logic_error on inconsistent structure or an opaque
     *  result without canonical successor identities. This does not certify
     *  physical trajectory coverage or existence.
     */
    void validate_structure() const {
        for (const auto& tree: _trees)
            tree.validate(tree.address);
    }

    /** @brief Adapt a supported immutable native run without projecting its Orbit.
     *  @details Supports a single value-owned tree, shared const tree or forest
     *  of the common EvolutionHistory. Unsupported run types return nullopt.
     */
    template<class Run>
    static std::optional<EvolutionGenealogyView> from_run(const std::shared_ptr<const Run>& run) {
        if (!run)
            return std::nullopt;
        if constexpr (requires { static_cast<Semantics>(run->semantics()); run->time_domain_type(); }) {
            EvolutionGenealogyView view(run, run->semantics(), run->time_domain_type());
            if constexpr (requires { view.add_forest(run->forest); }) {
                view.add_forest(run->forest);
                return view;
            } else if constexpr (requires { view.add_tree(run->history); }) {
                view.add_tree(run->history);
                return view;
            } else {
                return std::nullopt;
            }
        } else if constexpr (requires { static_cast<Semantics>(run->semantics); run->time_domain_type(); }) {
            EvolutionGenealogyView view(run, run->semantics, run->time_domain_type());
            if constexpr (requires { view.add_tree(run->history); }) {
                view.add_tree(run->history);
                return view;
            } else if constexpr (requires { view.add_tree(*run->history); }) {
                if (!run->history)
                    return std::nullopt;
                view.add_tree(*run->history);
                return view;
            } else {
                return std::nullopt;
            }
        } else {
            return std::nullopt;
        }
    }

  private:
    struct TreeAccess {
        const void* address;
        std::optional<DerivationTreeNodeId> (*root)(const void*);
        bool (*contains)(const void*, EvolutionCheckpointId);
        GenealogyCheckpoint (*describe)(const void*, GenealogyCheckpointId);
        GenealogyObservation (*observe)(const void*, EvolutionCheckpointId, const std::shared_ptr<const void>&);
        std::optional<GenealogyLocalResult> (*local_result)(const void*, EvolutionCheckpointId,
                                                            const std::shared_ptr<const void>&, TimeDomainType);
        void (*visit)(const void*, std::size_t, const Visitor&);
        void (*validate)(const void*);
    };

    std::shared_ptr<const void> _owner;
    Semantics _semantics;
    TimeDomainType _time_domain;
    std::vector<TreeAccess> _trees;

    EvolutionGenealogyView(std::shared_ptr<const void> owner, Semantics semantics, TimeDomainType domain)
        : _owner(std::move(owner)), _semantics(semantics), _time_domain(domain) {}

    /** @brief Resolve native meaning through the producing result, not edge topology.
     *  @details Results can resolve canonical successor IDs in their owning tree.
     */
    template<class Tree>
    static GenealogyOperation operation(const Tree& tree, EvolutionCheckpointId source, std::size_t ordinal) {
        const auto& result = tree.object(source.trajectory).entries.at(source.entry).result;
        if constexpr (requires { static_cast<GenealogyOperation>(result->genealogy_operation(ordinal, tree)); }) {
            if (result)
                return result->genealogy_operation(ordinal, tree);
        } else if constexpr (requires { static_cast<GenealogyOperation>(result->genealogy_operation(ordinal)); }) {
            if (result)
                return result->genealogy_operation(ordinal);
        }
        return GenealogyOperation::UNKNOWN;
    }

    template<class Tree>
    static GenealogyCheckpoint describe(const Tree& tree, GenealogyCheckpointId id) {
        const auto& trajectory = tree.object(id.native.trajectory);
        const auto& entry = trajectory.entries.at(id.native.entry);
        const auto retired = std::find(trajectory.retired_entries.begin(), trajectory.retired_entries.end(),
                                       id.native.entry) != trajectory.retired_entries.end();
        GenealogyCheckpoint result{id, entry.result ? GenealogyCheckpointStatus::COMMITTED : retired ? GenealogyCheckpointStatus::RETIRED
                                                                                                     : GenealogyCheckpointStatus::PENDING,
                                   {}};
        if (entry.origin) {
            const EvolutionCheckpointId source{id.native.trajectory, entry.origin->entry};
            result.incoming.push_back({
                {id.root_index, source},
                id,
                GenealogyEdgeKind::CONTINUATION,
                entry.origin->successor,
                operation(tree, source, entry.origin->successor)
            });
        } else if (id.native.entry == 0u) {
            const auto& metadata = tree.metadata(id.native.trajectory);
            if (!metadata.recombined_checkpoints.empty()) {
                for (const auto& source: metadata.recombined_checkpoints)
                    result.incoming.push_back({
                        {id.root_index, source},
                        id,
                        GenealogyEdgeKind::RECOMBINATION,
                        std::nullopt,
                        GenealogyOperation::RECOMBINATION
                    });
            } else if (metadata.origin) {
                const auto parent = tree.parent(id.native.trajectory);
                if (!parent)
                    throw std::logic_error("Genealogy branch has no parent trajectory");
                const EvolutionCheckpointId source{*parent, metadata.origin->entry};
                result.incoming.push_back({
                    {id.root_index, source},
                    id,
                    GenealogyEdgeKind::BRANCH,
                    metadata.origin->successor,
                    operation(tree, source, metadata.origin->successor)
                });
            }
        }
        return result;
    }

    template<class W, class R, class M>
    void add_tree(const EvolutionHistory<W, R, M>& tree) {
        using Tree = EvolutionHistory<W, R, M>;
        _trees.push_back({&tree,
                          [](const void* address) { return static_cast<const Tree*>(address)->root(); },
                          [](const void* address, EvolutionCheckpointId id) {
                              const auto& native = *static_cast<const Tree*>(address);
                              return native.contains(id.trajectory) && id.entry < native.object(id.trajectory).entries.size();
                          },
                          [](const void* address, GenealogyCheckpointId id) {
                              return describe(*static_cast<const Tree*>(address), id);
                          },
                          [](const void* address, EvolutionCheckpointId id, const std::shared_ptr<const void>& owner) {
                              const auto& native = *static_cast<const Tree*>(address);
                              const auto& work = native.object(id.trajectory).entries.at(id.entry).work;
                              GenealogyObservation observation;
                              if constexpr (requires { work.genealogy_observation(owner); })
                                  observation = work.genealogy_observation(owner);
                              observation.native_checkpoint = GenealogyNativeRef::alias(owner, work);
                              return observation;
                          },
                          [](const void* address, EvolutionCheckpointId id, const std::shared_ptr<const void>& owner,
                             [[maybe_unused]] TimeDomainType domain) -> std::optional<GenealogyLocalResult> {
                              const auto& native = *static_cast<const Tree*>(address);
                              const auto& local = native.object(id.trajectory).entries.at(id.entry).result;
                              if (!local)
                                  return std::nullopt;
                              GenealogyLocalResult result{GenealogyNativeRef::alias(owner, *local), std::nullopt, {}};
                              if constexpr (requires { local->successors.size(); })
                                  result.successor_count = local->successors.size();
                              if constexpr (requires { static_cast<GenealogyStopReason>(local->genealogy_stop_reason()); })
                                  result.stop_reason = static_cast<GenealogyStopReason>(local->genealogy_stop_reason());
                              if constexpr (requires {
                                                local->contributions.size();
                                                static_cast<EvolutionSetKind>(local->contributions.at(std::size_t{}).kind);
                                                local->contributions.at(std::size_t{}).enclosure;
                                            }) {
                                  result.contributions.reserve(local->contributions.size());
                                  for (const auto& contribution: local->contributions) {
                                      GenealogyContribution output{static_cast<EvolutionSetKind>(contribution.kind),
                                                                   GenealogyNativeRef::alias(owner, contribution.enclosure),
                                                                   {}};
                                      if constexpr (requires { GenealogyNativeRef::alias(owner, contribution.enclosure.time_function()); }) {
                                          if (domain == TimeDomainType::CONTINUOUS)
                                              output.continuous_time_function =
                                                  GenealogyNativeRef::alias(owner, contribution.enclosure.time_function());
                                      }
                                      if constexpr (requires { GenealogyNativeRef::alias(owner, *local->contribution_tick);
                                                 local->contribution_tick.has_value(); }) {
                                          if (domain == TimeDomainType::DISCRETE && local->contribution_tick.has_value())
                                              output.discrete_tick = GenealogyNativeRef::alias(owner, *local->contribution_tick);
                                      }
                                      result.contributions.push_back(std::move(output));
                                  }
                              }
                              return result;
                          },
                          [](const void* address, std::size_t index, const Visitor& visitor) {
                              const auto& native = *static_cast<const Tree*>(address);
                              const auto root = native.root();
                              if (!root)
                                  return;
                              std::vector<DerivationTreeNodeId> pending{*root};
                              while (!pending.empty()) {
                                  const auto node = pending.back();
                                  pending.pop_back();
                                  const auto& entries = native.object(node).entries;
                                  for (std::size_t i = 0u; i != entries.size(); ++i)
                                      visitor(describe(native, {
                                                                   index, {node, i}
                                      }));
                                  const auto children = native.children(node);
                                  pending.insert(pending.end(), children.rbegin(), children.rend());
                              }
                          },
                          [](const void* address) {
                              if constexpr (requires(const R& result) { static_cast<EvolutionCheckpointId>(result.successors.at(std::size_t{})); } || requires(const R& result) { static_cast<EvolutionCheckpointId>(result.successors.at(std::size_t{}).checkpoint); }) {
                                  validate_evolution_history(*static_cast<const Tree*>(address));
                              } else {
                                  (void)address;
                                  throw std::logic_error("Cannot validate opaque genealogy successor identities");
                              }
                          }});
    }

    template<class W, class R, class M>
    void add_forest(const EvolutionForest<W, R, M>& forest) {
        _trees.reserve(forest.roots.size());
        for (const auto& root: forest.roots)
            add_tree(root.history);
    }
};

} // namespace Ariadne

#endif // ARIADNE_EVOLUTION_GENEALOGY_HPP
