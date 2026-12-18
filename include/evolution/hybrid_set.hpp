/***************************************************************************
 *            evolution/hybrid_set.hpp
 *
 *  Copyright  2008-20  Pieter Collins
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
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Evolution.  If not, see <https://www.gnu.org/licenses/>.
 */

/** @file evolution/hybrid_set.hpp
 *  @brief Sets of states spanning discrete locations and continuous spaces.
 */

#ifndef ARIADNE_EVOLUTION_SET_HPP
#define ARIADNE_EVOLUTION_SET_HPP

#include <map>
#include <memory>
#include <optional>

#include "algebra/declarations.hpp"
#include "evolution/hybrid_graphics_interface.hpp"
#include "function/declarations.hpp"
#include "geometry/box.hpp"
#include "geometry/declarations.hpp"
#include "geometry/point.hpp"
#include "hybrid/hybrid_set.hpp"
#include "hybrid/hybrid_set_interface.hpp"
#include "hybrid/hybrid_space.hpp"
#include "numeric/declarations.hpp"
#include "set/curve.hpp"
#include "set/function_set.hpp"
#include "set/list_set.hpp"
#include "utility/container.hpp"
#include "utility/macros.hpp"
#include "utility/stlio.hpp"

namespace Ariadne {

template<class ES>
/** @brief HybridListSetConstIterator represents sets of states spanning discrete locations and continuous spaces. */
class HybridListSetConstIterator
    : public IteratorFacade<
          HybridListSetConstIterator<ES>,
          HybridBasicSet<ES>,
          ForwardTraversalTag,
          const HybridBasicSet<ES>&>

{
  public:
    typedef const HybridBasicSet<ES>& Reference;

  public:
    /** @brief Construct or destroy an instance. */
    HybridListSetConstIterator(const Map<DiscreteLocation, Pair<RealSpace, ListSet<ES>>>& map, Bool);
    /** @brief Perform the hybrid-system operation. */
    Bool equal(const HybridListSetConstIterator<ES>&) const;
    /** @brief Perform the hybrid-system operation. */
    const HybridBasicSet<ES>& dereference() const;
    /** @brief Perform the hybrid-system operation. */
    Void increment();

  private:
    /** @brief Perform the hybrid-system operation. */
    Void _increment_loc();

  private:
    typedef typename Map<DiscreteLocation, Pair<RealSpace, ListSet<ES>>>::ConstIterator LocationsIterator;
    typedef typename ListSet<ES>::ConstIterator BasicSetIterator;
    LocationsIterator _loc_begin;
    LocationsIterator _loc_end;
    LocationsIterator _loc_iter;
    BasicSetIterator _bs_iter;
    mutable HybridBasicSet<ES> hybrid_set;
};

//! \ingroup HybridSetSubModule
//! A set comprising a %ListSet in each location.
template<class ES>
/** @brief HybridListSet represents sets of states spanning discrete locations and continuous spaces. */
class HybridListSet {
    Map<DiscreteLocation, Pair<RealSpace, ListSet<ES>>> _locations;

  public:
    typedef typename Map<DiscreteLocation, Pair<RealSpace, ListSet<ES>>>::ConstIterator LocationsConstIterator;
    typedef typename Map<DiscreteLocation, Pair<RealSpace, ListSet<ES>>>::Iterator LocationsIterator;
    typedef HybridListSetConstIterator<ES> ConstIterator;

    HybridListSet() {}
    HybridListSet(const HybridBasicSet<ES>& hes) { this->adjoin(hes); }

    /** @brief Perform the hybrid-system operation. */
    ConstIterator begin() const {
        return ConstIterator(this->_locations, false);
    }
    /** @brief Perform the hybrid-system operation. */
    ConstIterator end() const {
        return ConstIterator(this->_locations, true);
    }

    /** @brief Return the requested property or representation. */
    LocationsConstIterator locations_begin() const {
        return this->_locations.begin();
    }
    /** @brief Return the requested property or representation. */
    LocationsConstIterator locations_end() const {
        return this->_locations.end();
    }

    //! \brief Returns the number of basic hybrid sets forming this object.
    SizeType size() const {
        SizeType s = 0;
        for (LocationsConstIterator _loc_iter = this->locations_begin();
             /** @brief Return the requested property or representation. */
             _loc_iter != this->locations_end(); ++_loc_iter) {
            /** @brief Return the requested property or representation. */
            s += _loc_iter->second.second.size();
        }
        return s;
    }

    const ListSet<ES>& operator[](const DiscreteLocation& q) const {
        /** @brief Construct or destroy an instance. */
        ARIADNE_ASSERT_MSG(this->_locations.find(q) != this->locations_end(), (*this) << " has no location " << q);
        return this->_locations.find(q)->second->second;
    }

    /** @brief Perform the hybrid-system operation. */
    Void insert(const DiscreteLocation& loc, const RealSpace& spc) {
        this->_locations.insert(loc, make_pair(spc, ListSet<ES>()));
    }
    /** @brief Perform the hybrid-system operation. */
    Void adjoin(const DiscreteLocation& loc, const RealSpace& spc, const ES& es) {
        /** @brief Perform the hybrid-system operation. */
        LocationsIterator loc_iter = this->_locations.find(loc);
        if (loc_iter != this->_locations.end()) {
            ARIADNE_PRECONDITION_MSG(loc_iter->second.first == spc,
                                     "Space " << loc_iter->second.first << " of location " << loc_iter->first << " differs from " << spc);
        } else {
            this->insert(loc, spc);
            loc_iter = this->_locations.find(loc);
        }
        loc_iter->second.second.adjoin(es);
    }
    /** @brief Perform the hybrid-system operation. */
    Void adjoin(const DiscreteLocation& loc, const ES& es) {
        /** @brief Construct or destroy an instance. */
        ARIADNE_ASSERT_MSG(this->_locations.find(loc) != this->_locations.end(), (*this) << " has no location " << loc);
        this->_locations[loc].second.adjoin(es);
    }
    /** @brief Perform the hybrid-system operation. */
    Void adjoin(const HybridBasicSet<ES>& hes) {
        this->adjoin(hes.location(), hes.space(), hes.euclidean_set());
    }
    /** @brief Perform the hybrid-system operation. */
    Void adjoin(const HybridListSet<ES>& hls) {
        for (LocationsConstIterator _loc_iter = hls.locations_begin();
             /** @brief Return the requested property or representation. */
             _loc_iter != hls.locations_end(); ++_loc_iter) {
            (*this)[_loc_iter->first].adjoin(_loc_iter->second);
        }
    }

    /** @brief Perform the hybrid-system operation. */
    HybridUpperBoxes bounding_boxes() const {
        HybridUpperBoxes result;
        for (LocationsConstIterator _loc_iter = this->locations_begin();
             /** @brief Return the requested property or representation. */
             _loc_iter != this->locations_end(); ++_loc_iter) {
            result[_loc_iter->first] = _loc_iter->second.bounding_boxes();
        }
        return result;
    }

    friend OutputStream& operator<<(OutputStream& os, const HybridListSet<ES>& hls) {
        return os << "HybridListSet" << hls._locations;
    }
};

template<class ES>
/** @brief ListSet represents sets of states spanning discrete locations and continuous spaces. */
class ListSet<HybridBasicSet<ES>>
    : public HybridListSet<ES> {
  public:
    using HybridListSet<ES>::HybridListSet;
};

template<class ES>
inline HybridListSetConstIterator<ES>::
    HybridListSetConstIterator(const Map<DiscreteLocation, Pair<RealSpace, ListSet<ES>>>& map, Bool end)
    : _loc_begin(map.begin()),
      _loc_end(map.end()),
      _loc_iter(end ? _loc_end : _loc_begin) {
    if (_loc_iter != _loc_end) {
        /** @brief Perform the hybrid-system operation. */
        _bs_iter = _loc_iter->second.second.begin();
        /** @brief Perform the hybrid-system operation. */
        this->_increment_loc();
    }
}

template<class ES>
inline Bool
    HybridListSetConstIterator<ES>::equal(const HybridListSetConstIterator<ES>& other) const {
    return this->_loc_iter == other._loc_iter && (this->_loc_iter == this->_loc_end || this->_bs_iter == other._bs_iter);
}

template<class ES>
inline const HybridBasicSet<ES>&
    HybridListSetConstIterator<ES>::dereference() const {
    this->hybrid_set = HybridBasicSet<ES>(_loc_iter->first, _loc_iter->second.first, *this->_bs_iter);
    return this->hybrid_set;
}

template<class ES>
inline Void
    HybridListSetConstIterator<ES>::increment() {
    ++this->_bs_iter;
    /** @brief Perform the hybrid-system operation. */
    this->_increment_loc();
}

template<class ES>
inline Void
    HybridListSetConstIterator<ES>::_increment_loc() {
    while (_bs_iter == _loc_iter->second.second.end()) {
        ++_loc_iter;
        if (_loc_iter == _loc_end) {
            return;
        }
        /** @brief Perform the hybrid-system operation. */
        _bs_iter = _loc_iter->second.second.begin();
    }
}

template<class DS, class HBS>
/** @brief HybridSpaceSetConstIterator represents sets of states spanning discrete locations and continuous spaces. */
class HybridSpaceSetConstIterator
    : public IteratorFacade<HybridSpaceSetConstIterator<DS, HBS>,
                            const HBS,
                            ForwardTraversalTag,
                            HBS const&>

{
  public:
    typedef HBS const& Reference;

  public:
    /** @brief Construct or destroy an instance. */
    HybridSpaceSetConstIterator(const Map<DiscreteLocation, DS>&, const HybridSpace& hspc, Bool);
    // Accept generic location-indexed storage without exposing its map.
    HybridSpaceSetConstIterator(
        typename Map<DiscreteLocation, DS>::ConstIterator first_iter,
        typename Map<DiscreteLocation, DS>::ConstIterator last_iter,
        const HybridSpace& hspc, Bool at_end);
    /** @brief Perform the hybrid-system operation. */
    Bool equal(const HybridSpaceSetConstIterator<DS, HBS>&) const;
    /** @brief Perform the hybrid-system operation. */
    const HBS& dereference() const;
    /** @brief Perform the hybrid-system operation. */
    Void increment();

  private:
    /** @brief Perform the hybrid-system operation. */
    Void increment_loc();

  private:
    typename Map<DiscreteLocation, DS>::ConstIterator _loc_begin;
    typename Map<DiscreteLocation, DS>::ConstIterator _loc_end;
    typename Map<DiscreteLocation, DS>::ConstIterator _loc_iter;
    // Polymorphic Paving iterators have no default constructor.
    std::optional<typename DS::ConstIterator> _bs_iter;
    HybridSpace hspc;
    mutable HBS hybrid_set;
};

template<class DS, class HBS>
inline Bool
    HybridSpaceSetConstIterator<DS, HBS>::equal(const HybridSpaceSetConstIterator<DS, HBS>& other) const {
    return this->_loc_iter == other._loc_iter && (this->_loc_iter == this->_loc_end || this->_bs_iter == other._bs_iter);
}

template<class DS, class HBS>
inline HBS const&
    HybridSpaceSetConstIterator<DS, HBS>::dereference() const {
    /** @brief Construct or destroy an instance. */
    this->hybrid_set = HBS(_loc_iter->first, this->hspc[_loc_iter->first], **this->_bs_iter);
    return this->hybrid_set;
}

template<class DS, class HBS>
inline Void
    HybridSpaceSetConstIterator<DS, HBS>::increment() {
    ++(*this->_bs_iter);
    /** @brief Perform the hybrid-system operation. */
    this->increment_loc();
}

} // namespace Ariadne

#endif // ARIADNE_EVOLUTION_SET_HPP
