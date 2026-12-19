/***************************************************************************
 *            hybrid_orbit.hpp
 *
 *  Copyright  2007-20  Pieter Collins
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

/** @file evolution/hybrid_orbit.hpp
 *  @brief Discrete and continuous orbit collections for hybrid systems.
 */

#ifndef ARIADNE_HYBRID_ORBIT_HPP
#define ARIADNE_HYBRID_ORBIT_HPP

#include <iostream>
#include <map>
#include <memory>
#include <utility>
#include <vector>

#include "drawing/labelled_graphics_interface.hpp"
#include "evolution/hybrid_enclosure.hpp"
#include "evolution/hybrid_set.hpp"
#include "evolution/orbit.hpp"
#include "numeric/numeric.hpp"
#include "set/function_set.hpp"

namespace Ariadne {

typedef FloatDP Time;

template<class ES>
class Orbit;

template<class BS>
class ListSet;
template<class X>
class Point;

/** @brief Grid represents discrete and continuous orbit collections for hybrid systems. */
class Grid;
/** @brief GridCell represents discrete and continuous orbit collections for hybrid systems. */
class GridCell;
/** @brief BinaryTreePaving represents discrete and continuous orbit collections for hybrid systems. */
class BinaryTreePaving;
/** @brief HybridGrid represents discrete and continuous orbit collections for hybrid systems. */
class HybridGrid;
/** @brief HybridGridCell represents discrete and continuous orbit collections for hybrid systems. */
class HybridGridCell;
/** @brief HybridPaving represents discrete and continuous orbit collections for hybrid systems. */
class HybridPaving;
/** @brief HybridTime represents discrete and continuous orbit collections for hybrid systems. */
class HybridTime;

/** @brief ContinuousTimeHybridAutomatonInterface represents discrete and continuous orbit collections for hybrid systems. */
class ContinuousTimeHybridAutomatonInterface;

/** @brief DiscreteLocation represents discrete and continuous orbit collections for hybrid systems. */
class DiscreteLocation;

typedef HybridBasicSet<InterpolatedCurve> HybridInterpolatedCurve;

/** @brief Apply the requested operation. */
template<class ES>
OutputStream& operator<<(OutputStream&, const Orbit<ES>&);

template<>
/** @brief Orbit represents discrete and continuous orbit collections for hybrid systems. */
class Orbit<HybridApproximatePoint>
    : public HybridDrawableInterface {
  public:
    /** @brief Construct the object. */
    Orbit(const HybridApproximatePoint& hpt, TimeDomainType domain = TimeDomainType::UNSPECIFIED);
    /** @brief Construct the object. */
    Orbit(List<HybridInterpolatedCurve> crvs, TimeDomainType domain = TimeDomainType::UNSPECIFIED);
    /** @brief Retain an immutable sampled run and defer curve projection. */
    template<class Run>
    static Orbit from_history(Run&& run) {
        if (run.forest.roots.size() != 1u)
            throw std::invalid_argument("A single hybrid Orbit requires exactly one physical root");
        using T = std::remove_cvref_t<Run>;
        auto handle = OrbitHistoryHandle::take(std::forward<Run>(run));
        const auto owned = handle.template get<T>();
        Orbit result(List<HybridInterpolatedCurve>{}, owned->time_domain_type());
        result._history = std::move(handle);
        result._projection = std::make_shared<EvolutionDetail::LazyOrbitProjection<Orbit>>(
            [owned]() { return owned->project_orbit(0u); });
        return result;
    }

    /** @brief Whether an actual genealogy is retained. */
    bool has_history() const noexcept { return static_cast<bool>(_history); }
    /** @brief Shared read-only ownership of the sampled run. */
    OrbitHistoryHandle history() const { return _history; }

    /** @brief Declared temporal domain of the producing evolution. */
    TimeDomainType time_domain_type() const { return _time_domain_type; }
    /** @brief Approximate trajectories have no validated set semantics. */
    Semantics semantics() const { return Semantics::NONE; }
    /** @brief Perform the specified evolution operation. */
    Void insert(HybridTime ht, const HybridApproximatePoint& hpt);
    /** @brief Return the requested evolution property. */
    SizeType size() const;
    /** @brief Perform the specified evolution operation. */
    const InterpolatedCurve& curve(Nat m) const;
    const List<HybridInterpolatedCurve>& curves() const { return _projection ? _projection->get().curves() : *_curves_ptr; }
    /** @brief Perform the specified evolution operation. */
    Void draw(CanvasInterface& c, const Set<DiscreteLocation>& l, const Variables2d& v) const;

  private:
    OrbitHistoryHandle _history;
    std::shared_ptr<const EvolutionDetail::LazyOrbitProjection<Orbit>> _projection;
    SharedPointer<List<HybridInterpolatedCurve>> _curves_ptr;
    TimeDomainType _time_domain_type;
};

template<>
/** @brief Orbit represents discrete and continuous orbit collections for hybrid systems. */
class Orbit<Vector<HybridApproximatePoint>>
    : public HybridDrawableInterface {
  public:
    /** @brief Construct the object. */
    Orbit(const Vector<HybridApproximatePoint>& vhpt, TimeDomainType domain = TimeDomainType::UNSPECIFIED);
    /** @brief Retain an immutable sampled run and defer curve projection. */
    template<class Run>
    static Orbit from_history(Run&& run) {
        using T = std::remove_cvref_t<Run>;
        auto handle = OrbitHistoryHandle::take(std::forward<Run>(run));
        const auto owned = handle.template get<T>();
        Orbit result(Vector<HybridApproximatePoint>(0u, HybridApproximatePoint()), owned->time_domain_type());
        result._history = std::move(handle);
        result._projection = std::make_shared<EvolutionDetail::LazyOrbitProjection<Orbit>>(
            [owned]() { return owned->project_orbit(); });
        return result;
    }

    /** @brief Whether an actual genealogy is retained. */
    bool has_history() const noexcept { return static_cast<bool>(_history); }
    /** @brief Shared read-only ownership of the sampled run. */
    OrbitHistoryHandle history() const { return _history; }

    /** @brief Declared temporal domain of the producing evolution. */
    TimeDomainType time_domain_type() const { return _time_domain_type; }
    /** @brief Approximate trajectories have no validated set semantics. */
    Semantics semantics() const { return Semantics::NONE; }
    /** @brief Perform the specified evolution operation. */
    Void insert(HybridTime ht, const HybridApproximatePoint& hpt, SizeType setNumber);
    //! The number of independent trajectories represented by this orbit.
    SizeType number_of_trajectories() const { return _projection ? _projection->get().number_of_trajectories() : _curves_ptr->size(); }
    /** @brief Return the requested evolution property. */
    SizeType size(SizeType setNumber) const;
    /** @brief Perform the specified evolution operation. */
    const InterpolatedCurve& curve(Nat setNumber, Nat step) const;
    const List<HybridInterpolatedCurve>& curves(Nat setNumber) const { return _projection ? _projection->get().curves(setNumber) : _curves_ptr->at(setNumber); }
    /** @brief Perform the specified evolution operation. */
    Void draw(CanvasInterface& c, const Set<DiscreteLocation>& l, const Variables2d& v) const;

  private:
    OrbitHistoryHandle _history;
    std::shared_ptr<const EvolutionDetail::LazyOrbitProjection<Orbit>> _projection;
    SharedPointer<Vector<List<HybridInterpolatedCurve>>> _curves_ptr;
    TimeDomainType _time_domain_type;
};

/** @brief Perform the specified evolution operation. */
Orbit<HybridApproximatePoint> extend_auxiliary(const Orbit<HybridApproximatePoint>& horb, const ContinuousTimeHybridAutomatonInterface& ha);

template<>
OutputStream&
    /** @brief Apply the requested operation. */
    operator<<(OutputStream& os, const Orbit<HybridApproximatePoint>& orb);

template<>
/** @brief Orbit represents discrete and continuous orbit collections for hybrid systems. */
class Orbit<HybridEnclosure>
    : public HybridDrawableInterface {
  public:
    typedef HybridEnclosure EnclosureType;
    typedef ListSet<HybridEnclosure> EnclosureListType;

    Orbit() {}
    Orbit(const EnclosureType& set, TimeDomainType domain = TimeDomainType::UNSPECIFIED,
          Semantics semantics = Semantics::NONE)
        : _initial(set), _time_domain_type(domain), _semantics(semantics) {}
    /** @brief Share the completed native run and defer its aggregate projection. */
    template<class Run>
    static Orbit from_history(std::shared_ptr<const Run> owned) {
        if (!owned)
            throw std::invalid_argument("Cannot retain an absent hybrid evolution history");
        Orbit result(owned->initial(), owned->time_domain_type(), owned->semantics);
        result._history = OrbitHistoryHandle::share(owned);
        result._projection = std::make_shared<EvolutionDetail::LazyOrbitProjection<Orbit>>(
            [owned]() { return owned->project_orbit(); });
        return result;
    }

    bool has_history() const noexcept { return static_cast<bool>(_history); }
    OrbitHistoryHandle history() const { return _history; }

    /** @brief Declared temporal domain of the producing evolution. */
    TimeDomainType time_domain_type() const { return _time_domain_type; }
    /** @brief Declared semantics of the producing evolution, not a coverage certificate. */
    Semantics semantics() const { return _semantics; }
    Void adjoin_reach(const EnclosureType& set) {
        _require_flat();
        this->_reach.adjoin(set);
    }
    Void adjoin_intermediate(const EnclosureType& set) {
        _require_flat();
        this->_intermediate.adjoin(set);
    }
    Void adjoin_final(const EnclosureType& set) {
        _require_flat();
        this->_final.adjoin(set);
    }

    Void adjoin_reach(const EnclosureListType& set) {
        _require_flat();
        this->_reach.adjoin(set);
    }
    Void adjoin_intermediate(const EnclosureListType& set) {
        _require_flat();
        this->_intermediate.adjoin(set);
    }
    Void adjoin_final(const EnclosureListType& set) {
        _require_flat();
        this->_final.adjoin(set);
    }

    const EnclosureType& initial() const { return this->_initial; }
    const EnclosureListType& reach() const { return _projection ? _projection->get().reach() : _reach; }
    const EnclosureListType& intermediate() const { return _projection ? _projection->get().intermediate() : _intermediate; }
    const EnclosureListType& final() const { return _projection ? _projection->get().final() : _final; }

    /** @brief Perform the specified evolution operation. */
    Void draw(CanvasInterface& c, const Set<DiscreteLocation>& l, const Variables2d& v) const;

  private:
    void _require_flat() const {
        if (has_history())
            throw std::logic_error("Cannot mutate the projection of a retained evolution history");
    }

    OrbitHistoryHandle _history;
    std::shared_ptr<const EvolutionDetail::LazyOrbitProjection<Orbit>> _projection;
    EnclosureType _initial;
    TimeDomainType _time_domain_type = TimeDomainType::UNSPECIFIED;
    Semantics _semantics = Semantics::NONE;
    friend class HybridContinuousTimeEvolverBase<ValidatedTag>;
    EnclosureListType _reach;
    EnclosureListType _intermediate;
    EnclosureListType _final;
};

template<>
OutputStream&
    /** @brief Apply the requested operation. */
    operator<<(OutputStream& os, const Orbit<HybridEnclosure>& orb);

} // namespace Ariadne

#endif // ARIADNE_HYBRID_ORBIT_HPP
