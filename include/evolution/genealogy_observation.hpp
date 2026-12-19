/***************************************************************************
 *            evolution/genealogy_observation.hpp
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

/** @file evolution/genealogy_observation.hpp
 *  @brief Owning read-only references to native genealogy observations.
 */

#ifndef ARIADNE_GENEALOGY_OBSERVATION_HPP
#define ARIADNE_GENEALOGY_OBSERVATION_HPP

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <type_traits>
#include <typeindex>
#include <vector>

#include "evolution/evolution_contribution.hpp"

namespace Ariadne {

/** @brief Immutable subobject reference retaining ownership of its native run. */
class GenealogyNativeRef {
  public:
    GenealogyNativeRef() = default;

    /** @brief Alias a stable lvalue subobject; owner must keep it alive. */
    template<class T>
    static GenealogyNativeRef alias(const std::shared_ptr<const void>& owner, T& value) {
        GenealogyNativeRef result;
        if (owner) {
            result._type = std::type_index(typeid(std::remove_cv_t<T>));
            result._value = std::shared_ptr<const void>(owner, std::addressof(value));
        }
        return result;
    }

    /** @brief Whether an actual object is retained. */
    explicit operator bool() const noexcept { return static_cast<bool>(_value); }

    /** @brief Retrieve shared ownership of the exact native object type. */
    template<class T>
    std::shared_ptr<const T> get() const {
        static_assert(std::is_same_v<T, std::remove_cvref_t<T>>,
                      "Query the unqualified concrete observation type");
        if (_type != std::type_index(typeid(T)))
            return {};
        return std::static_pointer_cast<const T>(_value);
    }

  private:
    std::type_index _type{typeid(void)};
    std::shared_ptr<const void> _value;
};

/** @brief Physical observation representation, independent of concrete evolver. */
enum class GenealogyStateKind : std::uint8_t {
    UNKNOWN,
    ORDINARY_ENCLOSURE,
    HYBRID_ENCLOSURE,
    ORDINARY_SAMPLE,
    HYBRID_SAMPLE
};

/** @brief Native clock representation, not a conversion to an approximate scalar. */
enum class GenealogyClockKind : std::uint8_t {
    UNKNOWN,
    INTEGER_TICK,          //!< Integer: native discrete index.
    DYADIC_EVOLUTION_TIME, //!< Dyadic: ordinary validated relative evolution clock.
    SAMPLED_TIME,          //!< FloatDP: ordinary approximate numerical clock.
    HYBRID_TIME,           //!< HybridTime: sampled physical time and jump count.
    PARAMETRIC_TIME        //!< ValidatedScalarMultivariateFunctionPatch: correlated absolute clock.
};

/** @brief Native state, clock and work references without projecting an Orbit.
 *  @details The enclosure retains its state/time maps, constraints and event
 *  history. A sampled point is not a validated continuous segment.
 */
struct GenealogyObservation {
    GenealogyStateKind state_kind = GenealogyStateKind::UNKNOWN;
    GenealogyClockKind clock_kind = GenealogyClockKind::UNKNOWN;
    GenealogyNativeRef state;
    GenealogyNativeRef clock;
    GenealogyNativeRef native_checkpoint;

    /** @brief Construct a view of stable state and clock subobjects. */
    template<class S, class T>
    static GenealogyObservation make(const std::shared_ptr<const void>& owner,
                                     GenealogyStateKind state_kind, S& state,
                                     GenealogyClockKind clock_kind, T& clock) {
        return {state_kind, clock_kind, GenealogyNativeRef::alias(owner, state), GenealogyNativeRef::alias(owner, clock), {}};
    }
};

/** @brief Explicit local output, not a new checkpoint.
 *  @details Continuous contributions expose the actual correlated time map.
 *  The discrete tick aliases an explicitly recorded native index, never an
 *  inference from the output role or enclosure clock.
 */
struct GenealogyContribution {
    EvolutionSetKind kind;
    GenealogyNativeRef enclosure;
    GenealogyNativeRef continuous_time_function;
    GenealogyNativeRef discrete_tick = {}; //!< Integer, when explicitly recorded.
};

/** @brief Recorded local stopping decision, independent of topology and proof status.
 *  @details NONE means no explicit stopping reason was recorded; UNKNOWN means
 *  the native result does not expose a recognized classification. A stopping
 *  reason may coexist with successors. HORIZON and TIME_LIMIT describe local
 *  numerical decisions, not proofs of exact-time coverage, nonemptiness or
 *  witness compatibility. Pending and retired checkpoints have no local result.
 */
enum class GenealogyStopReason : std::uint8_t {
    UNKNOWN,
    NONE,
    HORIZON,
    TIME_LIMIT,
    JUMP_LIMIT,
    TIME_AND_JUMP_LIMIT,
    TERMINATING_EVENT,
    BLOCKED,
    UNCERTIFIED,
    LOWER_SIZE_LIMIT,
    EMPTY,
    PAST_HORIZON,
    NO_CONTINUATION,
    INVARIANT_OR_PROGRESS,
    LIMIT_UNRESOLVED
};

/** @brief Committed native result and local outputs in recorded order. */
struct GenealogyLocalResult {
    GenealogyNativeRef native;
    std::optional<std::size_t> successor_count;
    std::vector<GenealogyContribution> contributions;
    GenealogyStopReason stop_reason = GenealogyStopReason::UNKNOWN;
};

} // namespace Ariadne

#endif // ARIADNE_GENEALOGY_OBSERVATION_HPP
