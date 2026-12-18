/***************************************************************************
 *            evolution/ordinary_recombination.hpp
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

/** @file evolution/ordinary_recombination.hpp
 *  @brief Common numerical grouping and replacement of ordinary checkpoints.
 */

#ifndef ARIADNE_ORDINARY_RECOMBINATION_HPP
#define ARIADNE_ORDINARY_RECOMBINATION_HPP

#include <cstddef>
#include <utility>
#include <vector>

#include "evolution/enclosure_recombiner.hpp"
#include "evolution/evolution_history.hpp"

namespace Ariadne::EvolutionDetail {

/** @brief Recombine compatible pending ordinary checkpoints at a native clock.
 *  @details The caller selects an eligible UPPER frontier and supplies its
 *  native clock and labelled chart accessors. No clock conversion or numerical
 *  step is performed here. Rejected groups remain unchanged. The replacement
 *  callback constructs fresh work from the output chart, never transferring
 *  chart-dependent adaptive history.
 */
template<class W, class R, class M, class Clock, class Chart, class Eligible, class MakeWork>
std::vector<EvolutionCheckpointId> recombine_ordinary_frontier(
    EvolutionHistory<W, R, M>& history, const std::vector<EvolutionCheckpointId>& frontier,
    std::size_t maximum_group_size, const EnclosureRecombinationContext& context,
    Clock clock, Chart chart, Eligible eligible, MakeWork make_work) {
    std::vector<EvolutionCheckpointId> ready;
    const auto work = [&](EvolutionCheckpointId id) -> const W& {
        return history.object(id.trajectory).entries.at(id.entry).work;
    };
    for (std::size_t first = 0u; first < frontier.size();) {
        const auto& anchor = work(frontier[first]);
        const auto& anchor_chart = chart(anchor);
        if (!eligible(anchor) || !ordinary_recombination_eligible(anchor_chart)) {
            ready.push_back(frontier[first++]);
            continue;
        }
        std::size_t end = first + 1u;
        while (end < frontier.size() && end - first < maximum_group_size) {
            const auto& candidate = work(frontier[end]);
            const auto& candidate_chart = chart(candidate);
            if (clock(candidate) != clock(anchor) || !eligible(candidate) ||
                !ordinary_recombination_eligible(candidate_chart) ||
                candidate_chart.state_space() != anchor_chart.state_space() ||
                candidate_chart.auxiliary_space() != anchor_chart.auxiliary_space() ||
                !compatible_recombination_charts(anchor_chart, candidate_chart))
                break;
            ++end;
        }
        std::vector<EvolutionCheckpointId> group(frontier.begin() + static_cast<std::ptrdiff_t>(first),
                                                  frontier.begin() + static_cast<std::ptrdiff_t>(end));
        first = end;
        if (group.size() < 2u) {
            ready.push_back(group.front());
            continue;
        }
        List<Enclosure> sources;
        for (const auto id: group)
            sources.append(chart(work(id)).euclidean_set());
        const auto result = ReferenceEnclosureRecombiner{}.recombine(sources, context);
        if (result.outputs.empty() || result.outputs.size() >= group.size() ||
            !result.discarded_sources.empty() || !result.radius_limit_satisfied ||
            !has_complete_recombination_provenance(result, group.size())) {
            ready.insert(ready.end(), group.begin(), group.end());
            continue;
        }
        std::vector<EvolutionReplacement<W, M>> replacements;
        replacements.reserve(result.outputs.size());
        for (const auto& output: result.outputs) {
            const auto& representative = work(group[output.source_indices.front()]);
            const auto& labels = chart(representative);
            M metadata;
            for (const auto index: output.source_indices)
                metadata.recombined_checkpoints.push_back(group[index]);
            replacements.push_back({make_work(representative, LabelledEnclosure(
                                        output.enclosure, labels.state_space(), labels.auxiliary_space())),
                                    std::move(metadata)});
        }
        const auto next = publish_recombination(history, group, std::move(replacements));
        ready.insert(ready.end(), next.begin(), next.end());
    }
    return ready;
}

} // namespace Ariadne::EvolutionDetail

#endif // ARIADNE_ORDINARY_RECOMBINATION_HPP
