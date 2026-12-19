/***************************************************************************
 *            evolution/initial_subdivision.hpp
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

/** @file evolution/initial_subdivision.hpp
 *  @brief Bounded initial-domain partitioning, separate from evolution steps.
 */
#ifndef ARIADNE_INITIAL_SUBDIVISION_HPP
#define ARIADNE_INITIAL_SUBDIVISION_HPP

#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "evolution/enclosure.hpp"
#include "evolution/evolution_history.hpp"

namespace Ariadne::EvolutionDetail {

/** @brief Partition the original admissible initial source, never reached work.
 *  @details Restrict copies of its chart to closed subdomains.
 *  Preserve constraints, time and physical parameter maps, and discard only
 *  proved-empty pieces. An absent result means no useful bisection was found.
 *  Applicable to either UPPER or LOWER admission. The caller must supply
 *  an actual admissible initial source, not a reached outer enclosure.
 *  Neither the partition nor unresolved nonemptiness is a witness certificate.
 */
template<class E, class ContinuousChart>
std::optional<std::vector<E>>
    initial_subdivision_pieces(const E& initial, ContinuousChart continuous_chart) {
    auto source = initial;
    const auto& chart = continuous_chart(source);
    if (chart.number_of_parameters() == 0u || definitely(chart.is_empty()))
        return std::nullopt;
    const auto domain = chart.reduced_domain();
    const auto subdomains = chart.splitting_subdomains_zeroth_order();
    if (subdomains.size() != 2u || same(subdomains[0u], domain) || same(subdomains[1u], domain))
        return std::nullopt;
    std::vector<E> pieces;
    for (const auto& subdomain: subdomains) {
        auto piece = source;
        piece.restrict(subdomain);
        if (!definitely(continuous_chart(piece).is_empty()))
            pieces.push_back(std::move(piece));
    }
    return pieces;
}

/** @brief Partition an ordinary labelled initial source. */
inline std::optional<std::vector<LabelledEnclosure>>
    initial_subdivision_pieces(const LabelledEnclosure& initial) {
    return initial_subdivision_pieces(initial, [](const LabelledEnclosure& enclosure) -> const Enclosure& {
        return enclosure.euclidean_set();
    });
}

/** @brief Commit all initial partition operations before scheduling numerical propagation.
 *  @details The original source remains the root. The depth budget bounds
 *  the number of bisections on each branch; leaves are admitted in left-to-right
 *  order. The partition callback returns no result when a seed should be
 *  admitted unchanged. No evolution callback is invoked during this phase.
 */
template<class W, class R, class M, class Partition>
std::vector<EvolutionCheckpointId> publish_initial_admission(
    EvolutionHistory<W, R, M>& history, std::vector<EvolutionCheckpointId>& publication_order,
    EvolutionCheckpointId root, std::size_t depth, Partition partition,
    std::size_t maximum_checkpoints = std::numeric_limits<std::size_t>::max()) {
    if (maximum_checkpoints == 0u)
        throw std::invalid_argument("Initial admission requires a positive checkpoint budget");
    std::size_t created = 1u;
    std::vector<EvolutionCheckpointId> admitted;
    std::vector<std::pair<EvolutionCheckpointId, std::size_t>> pending{
        {root, depth}
    };
    while (!pending.empty()) {
        const auto [id, remaining] = pending.back();
        pending.pop_back();
        if (remaining != 0u) {
            const auto& work = history.object(id.trajectory).entries.at(id.entry).work;
            if (auto local = partition(work)) {
                if (local->successors.size() > maximum_checkpoints - created)
                    throw std::length_error("Initial subdivision exceeds checkpoint budget");
                const auto next = publish_evolution_step(history, publication_order, id, std::move(*local), true);
                created += next.size();
                for (auto it = next.rbegin(); it != next.rend(); ++it)
                    pending.emplace_back(*it, remaining - 1u);
                continue;
            }
        }
        admitted.push_back(id);
    }
    return admitted;
}

} // namespace Ariadne::EvolutionDetail

#endif // ARIADNE_INITIAL_SUBDIVISION_HPP
