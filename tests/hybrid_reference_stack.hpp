/***************************************************************************
 *            hybrid_reference_stack.hpp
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

/** @file tests/hybrid_reference_stack.hpp
 *  @brief Independent sequential reference consumer for hybrid numerical steps.
 *  @details Test-only oracle; not part of the installed evolution library.
 */

#ifndef ARIADNE_TEST_HYBRID_REFERENCE_STACK_HPP
#define ARIADNE_TEST_HYBRID_REFERENCE_STACK_HPP

#include <atomic>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include "evolution/hybrid_evolution_backend.hpp"

namespace Ariadne::Testing {

// Independent LIFO executor: a test consumer of the same numerical callback.
class StackBackend : public HybridEvolutionBackendInterface {
    Orbit<HybridEnclosure> _orbit;
    std::vector<HybridEvolutionWorkItem> _pending;

  public:
    explicit StackBackend(const HybridEnclosure& initial, Semantics declared_semantics = Semantics::NONE)
        : _orbit(initial, TimeDomainType::UNSPECIFIED, declared_semantics), _pending{
                                                                                {initial, HybridEvolutionPhase::PROCESS_STARTING_EVENTS}
    } {}
    Void run(const StepFunction& advance) override {
        while (!_pending.empty()) {
            auto item = std::move(_pending.back());
            _pending.pop_back();
            auto result = advance(item, {_orbit.reach().size(), _orbit.intermediate().size(), _orbit.final().size()});
            for (const auto& contribution: result.contributions) {
                switch (contribution.kind) {
                    case HybridEvolutionSetKind::REACH:
                        _orbit.adjoin_reach(contribution.enclosure);
                        break;
                    case HybridEvolutionSetKind::INTERMEDIATE:
                        _orbit.adjoin_intermediate(contribution.enclosure);
                        break;
                    case HybridEvolutionSetKind::FINAL:
                        _orbit.adjoin_final(contribution.enclosure);
                        break;
                    default:
                        throw std::logic_error("Unexpected contribution");
                }
            }
            for (auto& successor: result.successors)
                _pending.push_back(std::move(successor.work));
        }
    }
    Orbit<HybridEnclosure> release_orbit() override { return std::move(_orbit); }
};

class StackFactory : public HybridEvolutionBackendFactoryInterface {
    std::shared_ptr<std::atomic<std::size_t>> _created;
    Semantics _declared_semantics;

  public:
    explicit StackFactory(std::shared_ptr<std::atomic<std::size_t>> created = std::make_shared<std::atomic<std::size_t>>(0u),
                          Semantics declared_semantics = Semantics::NONE)
        : _created(std::move(created)), _declared_semantics(declared_semantics) {}
    StackFactory* clone() const override { return new StackFactory(*this); }
    std::unique_ptr<HybridEvolutionBackendInterface> create(const HybridEnclosure& initial, const Real&) const override {
        ++*_created;
        return std::make_unique<StackBackend>(initial, _declared_semantics);
    }
};

} // namespace Ariadne::Testing

#endif // ARIADNE_TEST_HYBRID_REFERENCE_STACK_HPP
