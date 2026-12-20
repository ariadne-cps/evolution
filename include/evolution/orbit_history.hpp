/***************************************************************************
 *            evolution/orbit_history.hpp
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

/** @file evolution/orbit_history.hpp
 *  @brief Read-only ownership and lazy projections of completed evolution histories.
 */

#ifndef ARIADNE_ORBIT_HISTORY_HPP
#define ARIADNE_ORBIT_HISTORY_HPP

#include <functional>
#include <memory>
#include <mutex>
#include <type_traits>
#include <typeindex>
#include <utility>

#include "evolution/evolution_genealogy.hpp"

namespace Ariadne {

/** @brief Owning, type-erased access to a concrete, immutable genealogy run.
 *  @details Copies share immutable native storage. An empty value means no
 *  history was retained, for example in a manually assembled Orbit.
 *  Presence does not imply any certificate.
 *  This header deliberately does not depend on specific evolvers or Orbits.
 */
class OrbitHistory {
  public:
    OrbitHistory() = default;

    /** @brief Transfer a completed run into shared read-only storage. */
    template<class Run>
    static OrbitHistory take(Run&& run) {
        static_assert(!std::is_lvalue_reference_v<Run> && !std::is_const_v<std::remove_reference_t<Run>>,
                      "Transfer an owned, non-const evolution run");
        using T = std::remove_cvref_t<Run>;
        return share(std::make_shared<const T>(std::forward<Run>(run)));
    }

    /** @brief Share an already immutable, completed native run without copying it. */
    template<class Run>
    static OrbitHistory share(std::shared_ptr<const Run> run) {
        OrbitHistory result;
        if (run) {
            result._type = std::type_index(typeid(Run));
            if constexpr (requires { run->time_domain_type(); })
                result._time_domain = run->time_domain_type();
            if constexpr (requires { static_cast<Semantics>(run->semantics()); })
                result._semantics = run->semantics();
            else if constexpr (requires { static_cast<Semantics>(run->semantics); })
                result._semantics = run->semantics;
            result._run = std::move(run);
            result._view = [](const std::shared_ptr<const void>& owner) {
                return EvolutionGenealogyView::from_run(std::static_pointer_cast<const Run>(owner));
            };
        }
        return result;
    }

    /** @brief Whether an actual history is retained. */
    explicit operator bool() const noexcept { return static_cast<bool>(_run); }

    /** @brief Temporal domain declared by the producing evolution. */
    TimeDomainType time_domain_type() const noexcept { return _time_domain; }
    /** @brief Generating semantics, not an assertion of temporal coverage. */
    Semantics semantics() const noexcept { return _semantics; }

    /** @brief Low-level native inspection for numerical consumers and diagnostics.
     *  @details Application-level algorithms accept OrbitHistory directly.
     */
    template<class Run>
    std::shared_ptr<const Run> get() const {
        static_assert(std::is_same_v<Run, std::remove_cvref_t<Run>>,
                      "Query the unqualified concrete evolution run type");
        if (_type != std::type_index(typeid(Run)))
            return {};
        return std::static_pointer_cast<const Run>(_run);
    }

    /** @brief Obtain a uniform structural view, without materializing Orbit collections. */
    std::optional<EvolutionGenealogyView> genealogy() const {
        return _run && _view ? _view(_run) : std::nullopt;
    }

  private:
    std::optional<EvolutionGenealogyView> (*_view)(const std::shared_ptr<const void>&) = nullptr;
    std::type_index _type{typeid(void)};
    TimeDomainType _time_domain = TimeDomainType::UNSPECIFIED;
    Semantics _semantics = Semantics::NONE;
    std::shared_ptr<const void> _run;
};

/** @brief Compatibility name for existing low-level history users. */
using OrbitHistoryHandle = OrbitHistory;

namespace EvolutionDetail {

/** @brief Materialize one immutable projection on first access, sharing it between copies.
 *  @details call_once also permits concurrent readers; a failed projection may
 *  be retried. The builder owns its input history, never a borrowed reference.
 */
template<class O>
class LazyOrbitProjection {
  public:
    explicit LazyOrbitProjection(std::function<O()> build) : _build(std::move(build)) {}

    const O& get() const {
        std::call_once(_once, [this]() {
            _projection = std::make_shared<const O>(_build());
        });
        return *_projection;
    }

  private:
    const std::function<O()> _build;
    mutable std::once_flag _once;
    mutable std::shared_ptr<const O> _projection;
};

} // namespace EvolutionDetail
} // namespace Ariadne

#endif // ARIADNE_ORBIT_HISTORY_HPP
