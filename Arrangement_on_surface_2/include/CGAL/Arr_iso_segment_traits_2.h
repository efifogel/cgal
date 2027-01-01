// Copyright (c) 2026 Tel-Aviv University (Israel).
// All rights reserved.
//
// This file is part of CGAL (www.cgal.org).
//
// $URL$
// $Id$
// SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s) : Efi Fogel    <efifogel@gmail.com>

#ifndef CGAL_ARR_ISO_SEGMENT_TRAITS_2_H
#define CGAL_ARR_ISO_SEGMENT_TRAITS_2_H

#include <CGAL/license/Arrangement_on_surface_2.h>

#include <CGAL/disable_warnings.h>

/*! \file
 * The traits-class for arrangements of axis-parallel (horizontal and vertical)
 * segments.
 */

#include <cstddef>
#include <utility>
#include <variant>

#include <CGAL/Arr_enums.h>
#include <CGAL/Arr_tags.h>
#include <CGAL/Bbox_2.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Origin.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/assertions.h>
#include <CGAL/enum.h>
#include <CGAL/number_utils.h>
#include <CGAL/tags.h>

namespace CGAL {

/*! \class A representation of an axis-parallel segment, as used by the
 * Arr_iso_segment_traits_2 traits-class.
 *
 * The endpoints are stored in lexicographic order; the direction and the
 * orientation (horizontal or vertical) are stored as flags, so obtaining any
 * of them does not involve a geometric predicate.
 */
template <typename Kernel_ = Exact_predicates_inexact_constructions_kernel>
class Arr_iso_segment_2 {
public:
  using Kernel = Kernel_;
  using Point_2 = typename Kernel::Point_2;
  using Segment_2 = typename Kernel::Segment_2;

private:
  Point_2 m_left;                   // the lexicographically smaller endpoint.
  Point_2 m_right;                  // the lexicographically larger endpoint.
  bool m_is_vert = false;           // is the segment vertical.
  bool m_is_directed_right = true;  // is directed from m_left to m_right.

public:
  /*! constructs default. */
  Arr_iso_segment_2() = default;

  /*! constructs a segment from two endpoints.
   * \param source the source point.
   * \param target the target point.
   * \pre `source` and `target` differ in exactly one coordinate.
   */
  Arr_iso_segment_2(const Point_2& source, const Point_2& target) { init(source, target, Kernel()); }

  /*! constructs a segment from two endpoints using a given kernel object. */
  Arr_iso_segment_2(const Point_2& source, const Point_2& target, const Kernel& kernel)
  { init(source, target, kernel); }

  /*! constructs a segment from a kernel segment.
   * \pre `seg` is not degenerate and it is either horizontal or vertical.
   */
  Arr_iso_segment_2(const Segment_2& seg) {
    Kernel kernel;
    auto ctr_vertex = kernel.construct_vertex_2_object();
    init(ctr_vertex(seg, 0), ctr_vertex(seg, 1), kernel);
  }

  /*! constructs a segment from all fields.
   * \pre `left` is lexicographically smaller than `right`.
   */
  Arr_iso_segment_2(const Point_2& left, const Point_2& right, bool is_vert, bool is_directed_right) :
    m_left(left),
    m_right(right),
    m_is_vert(is_vert),
    m_is_directed_right(is_directed_right)
  {}

  /*! obtains the (lexicographically) left endpoint. */
  const Point_2& left() const { return m_left; }

  /*! obtains the (lexicographically) right endpoint. */
  const Point_2& right() const { return m_right; }

  /*! obtains the source point. */
  const Point_2& source() const { return m_is_directed_right ? m_left : m_right; }

  /*! obtains the target point. */
  const Point_2& target() const { return m_is_directed_right ? m_right : m_left; }

  /*! determines whether the segment is vertical. */
  bool is_vertical() const { return m_is_vert; }

  /*! determines whether the segment is directed lexicographically from left to right. */
  bool is_directed_right() const { return m_is_directed_right; }

  /*! sets the (lexicographically) left endpoint.
   * \pre `p` lies on the supporting line to the left of the right endpoint.
   */
  void set_left(const Point_2& p) { m_left = p; }

  /*! sets the (lexicographically) right endpoint.
   * \pre `p` lies on the supporting line to the right of the left endpoint.
   */
  void set_right(const Point_2& p) { m_right = p; }

  /*! obtains the segment with the opposite direction. */
  Arr_iso_segment_2 flip() const { return Arr_iso_segment_2(m_left, m_right, m_is_vert, ! m_is_directed_right); }

  /*! casts to a kernel segment. */
  operator Segment_2() const { return Kernel().construct_segment_2_object()(source(), target()); }

  /*! obtains a bounding box of the segment. */
  Bbox_2 bbox() const {
    auto ctr_bbox = Kernel().construct_bbox_2_object();
    return ctr_bbox(m_left) + ctr_bbox(m_right);
  }

private:
  void init(const Point_2& source, const Point_2& target, const Kernel& kernel) {
    Comparison_result res = kernel.compare_x_2_object()(source, target);
    m_is_vert = (res == EQUAL);
    if (m_is_vert) {
      res = kernel.compare_y_2_object()(source, target);
      CGAL_precondition_msg(res != EQUAL, "Cannot construct a degenerate segment.");
    }
    else {
      CGAL_precondition_msg(kernel.compare_y_2_object()(source, target) == EQUAL,
                            "The segment must be either horizontal or vertical.");
    }
    m_is_directed_right = (res == SMALLER);
    m_left = m_is_directed_right ? source : target;
    m_right = m_is_directed_right ? target : source;
  }
};

/*! \class A traits class for maintaining an arrangement of axis-parallel
 * segments, that is, segments that are either horizontal or vertical.
 *
 * Every coordinate of every point of such an arrangement is a coordinate of an
 * input endpoint: the intersection point of a vertical segment and a horizontal
 * segment takes its x-coordinate from the former and its y-coordinate from the
 * latter. All predicates amount to comparisons of coordinates. Therefore, the
 * arrangement is exact even if the kernel does not support exact constructions.
 */
template <typename Kernel_ = Exact_predicates_inexact_constructions_kernel>
class Arr_iso_segment_traits_2 : public Kernel_ {
public:
  using Kernel = Kernel_;
  using FT = typename Kernel::FT;

  // Category tags:
  using Has_left_category = Tag_true;
  using Has_merge_category = Tag_true;

  using Left_side_category = Arr_oblivious_side_tag;
  using Bottom_side_category = Arr_oblivious_side_tag;
  using Top_side_category = Arr_oblivious_side_tag;
  using Right_side_category = Arr_oblivious_side_tag;

  using Point_2 = typename Kernel::Point_2;
  using X_monotone_curve_2 = Arr_iso_segment_2<Kernel>;
  using Curve_2 = X_monotone_curve_2;
  using Multiplicity = std::size_t;

private:
  using Self = Arr_iso_segment_traits_2<Kernel>;

  /*! A base of the functors that need the traits (in case it has state). */
  class Functor_base {
  protected:
    const Self& m_traits;
    Functor_base(const Self& traits) : m_traits(traits) {}
  };

public:
  /*! constructs default. */
  Arr_iso_segment_traits_2() {}

  /// \name Basic Functor Definitions
  //@{

  using Compare_x_2 = typename Kernel::Compare_x_2;
  using Compare_xy_2 = typename Kernel::Compare_xy_2;

  class Construct_min_vertex_2 {
  public:
    /*! obtains the left endpoint of an \f$x\f$-monotone curve. */
    const Point_2& operator()(const X_monotone_curve_2& xcv) const { return xcv.left(); }
  };

  /*! obtains a `Construct_min_vertex_2` functor object. */
  Construct_min_vertex_2 construct_min_vertex_2_object() const { return Construct_min_vertex_2(); }

  class Construct_max_vertex_2 {
  public:
    /*! obtains the right endpoint of an \f$x\f$-monotone curve. */
    const Point_2& operator()(const X_monotone_curve_2& xcv) const { return xcv.right(); }
  };

  /*! obtains a `Construct_max_vertex_2` functor object. */
  Construct_max_vertex_2 construct_max_vertex_2_object() const { return Construct_max_vertex_2(); }

  class Is_vertical_2 {
  public:
    /*! determines whether an \f$x\f$-monotone curve is vertical. */
    bool operator()(const X_monotone_curve_2& xcv) const { return xcv.is_vertical(); }
  };

  /*! obtains an `Is_vertical_2` functor object. */
  Is_vertical_2 is_vertical_2_object() const { return Is_vertical_2(); }

  class Compare_y_at_x_2 : private Functor_base {
    friend class Arr_iso_segment_traits_2<Kernel>;
    using Functor_base::Functor_base;

  public:
    /*! compares the \f$y\f$-coordinate of a point and an \f$x\f$-monotone curve
     * at the \f$x\f$-coordinate of the point.
     * \param p the point.
     * \param xcv the curve.
     * \pre `p` is in the \f$x\f$-range of `xcv`.
     * \return `SMALLER` if `p` is below `xcv`; `LARGER` if `p` is above `xcv`;
     *         `EQUAL` if `p` lies on `xcv`.
     */
    Comparison_result operator()(const Point_2& p, const X_monotone_curve_2& xcv) const {
      CGAL_precondition(this->m_traits.is_in_x_range_2_object()(xcv, p));
      const Kernel& kernel = this->m_traits;
      auto cmp_y = kernel.compare_y_2_object();
      const Comparison_result res = cmp_y(p, xcv.left());
      if (! xcv.is_vertical() || (res != LARGER)) return res;
      return (cmp_y(p, xcv.right()) == LARGER) ? LARGER : EQUAL;
    }
  };

  /*! obtains a `Compare_y_at_x_2` functor object. */
  Compare_y_at_x_2 compare_y_at_x_2_object() const { return Compare_y_at_x_2(*this); }

  class Compare_y_at_x_left_2 : private Functor_base {
    friend class Arr_iso_segment_traits_2<Kernel>;
    using Functor_base::Functor_base;

  public:
    /*! compares the \f$y\f$-value of two \f$x\f$-monotone curves immediately to
     * the left of a common point; a vertical curve is below a horizontal one.
     * \pre `p` lies on both curves, and both are defined (lexicographically) to
     *      its left.
     */
    Comparison_result operator()(const X_monotone_curve_2& xcv1, const X_monotone_curve_2& xcv2,
                                 const Point_2& CGAL_precondition_code(p)) const {
      CGAL_precondition_code(auto cmp_y_at_x = this->m_traits.compare_y_at_x_2_object());
      CGAL_precondition_code(auto cmp_xy = this->m_traits.compare_xy_2_object());
      CGAL_precondition((cmp_y_at_x(p, xcv1) == EQUAL) && (cmp_y_at_x(p, xcv2) == EQUAL));
      CGAL_precondition((cmp_xy(xcv1.left(), p) == SMALLER) && (cmp_xy(xcv2.left(), p) == SMALLER));
      if (xcv1.is_vertical() == xcv2.is_vertical()) return EQUAL;
      return xcv1.is_vertical() ? SMALLER : LARGER;
    }
  };

  /*! obtains a `Compare_y_at_x_left_2` functor object. */
  Compare_y_at_x_left_2 compare_y_at_x_left_2_object() const { return Compare_y_at_x_left_2(*this); }

  class Compare_y_at_x_right_2 : private Functor_base {
    friend class Arr_iso_segment_traits_2<Kernel>;
    using Functor_base::Functor_base;

  public:
    /*! compares the \f$y\f$-value of two \f$x\f$-monotone curves immediately to
     * the right of a common point; a vertical curve is above a horizontal one.
     * \pre `p` lies on both curves, and both are defined (lexicographically) to
     *      its right.
     */
    Comparison_result operator()(const X_monotone_curve_2& xcv1, const X_monotone_curve_2& xcv2,
                                 const Point_2& CGAL_precondition_code(p)) const {
      CGAL_precondition_code(auto cmp_y_at_x = this->m_traits.compare_y_at_x_2_object());
      CGAL_precondition_code(auto cmp_xy = this->m_traits.compare_xy_2_object());
      CGAL_precondition((cmp_y_at_x(p, xcv1) == EQUAL) && (cmp_y_at_x(p, xcv2) == EQUAL));
      CGAL_precondition((cmp_xy(xcv1.right(), p) == LARGER) && (cmp_xy(xcv2.right(), p) == LARGER));
      if (xcv1.is_vertical() == xcv2.is_vertical()) return EQUAL;
      return xcv1.is_vertical() ? LARGER : SMALLER;
    }
  };

  /*! obtains a `Compare_y_at_x_right_2` functor object. */
  Compare_y_at_x_right_2 compare_y_at_x_right_2_object() const { return Compare_y_at_x_right_2(*this); }

  class Equal_2 : private Functor_base {
    friend class Arr_iso_segment_traits_2<Kernel>;
    using Functor_base::Functor_base;

  public:
    /*! determines whether two \f$x\f$-monotone curves have the same graph. */
    bool operator()(const X_monotone_curve_2& xcv1, const X_monotone_curve_2& xcv2) const {
      return (xcv1.is_vertical() == xcv2.is_vertical()) &&
        operator()(xcv1.left(), xcv2.left()) && operator()(xcv1.right(), xcv2.right());
    }

    /*! determines whether two points are the same. */
    bool operator()(const Point_2& p1, const Point_2& p2) const {
      const Kernel& kernel = this->m_traits;
      return kernel.equal_2_object()(p1, p2);
    }
  };

  /*! obtains an `Equal_2` functor object. */
  Equal_2 equal_2_object() const { return Equal_2(*this); }
  //@}

  /// \name Intersections, Subdivisions, and Mergings
  //@{

  class Do_intersect_2 : private Functor_base {
    friend class Arr_iso_segment_traits_2<Kernel>;
    using Functor_base::Functor_base;

  public:
    /*! determines whether two \f$x\f$-monotone curves intersect.
     * \param xcv1 the first curve.
     * \param xcv2 the second curve.
     * \param consider_common_endpoints indicates whether an intersection that
     *        consists of a common endpoint counts.
     */
    bool operator()(const X_monotone_curve_2& xcv1, const X_monotone_curve_2& xcv2,
                    bool consider_common_endpoints = true) const {
      const Kernel& kernel = this->m_traits;
      auto cmp_x = kernel.compare_x_2_object();
      auto cmp_y = kernel.compare_y_2_object();
      if (xcv1.is_vertical() != xcv2.is_vertical()) {
        const X_monotone_curve_2& h = xcv1.is_vertical() ? xcv2 : xcv1;
        const X_monotone_curve_2& v = xcv1.is_vertical() ? xcv1 : xcv2;
        const Comparison_result xl = cmp_x(v.left(), h.left());
        if (xl == SMALLER) return false;
        const Comparison_result xr = cmp_x(v.left(), h.right());
        if (xr == LARGER) return false;
        const Comparison_result yb = cmp_y(h.left(), v.left());
        if (yb == SMALLER) return false;
        const Comparison_result yt = cmp_y(h.left(), v.right());
        if (yt == LARGER) return false;
        return consider_common_endpoints || ((xl != EQUAL) && (xr != EQUAL)) || ((yb != EQUAL) && (yt != EQUAL));
      }

      // The segments are parallel.
      const bool is_vert = xcv1.is_vertical();
      if ((is_vert ? cmp_x(xcv1.left(), xcv2.left()) : cmp_y(xcv1.left(), xcv2.left())) != EQUAL) return false;
      auto cmp = [&](const Point_2& p, const Point_2& q) { return is_vert ? cmp_y(p, q) : cmp_x(p, q); };
      const Comparison_result res1 = cmp(xcv1.right(), xcv2.left());
      if (res1 == SMALLER) return false;
      const Comparison_result res2 = cmp(xcv2.right(), xcv1.left());
      if (res2 == SMALLER) return false;
      return consider_common_endpoints || ((res1 != EQUAL) && (res2 != EQUAL));
    }
  };

  /*! obtains a `Do_intersect_2` functor object. */
  Do_intersect_2 do_intersect_2_object() const { return Do_intersect_2(*this); }

  class Make_x_monotone_2 {
  public:
    /*! subdivides a curve into \f$x\f$-monotone curves; a segment is always
     * (weakly) \f$x\f$-monotone, so a single object is inserted.
     */
    template <typename OutputIterator>
    OutputIterator operator()(const Curve_2& cv, OutputIterator oi) const {
      using Make_x_monotone_result = std::variant<Point_2, X_monotone_curve_2>;
      *oi++ = Make_x_monotone_result(cv);
      return oi;
    }
  };

  /*! obtains a `Make_x_monotone_2` functor object. */
  Make_x_monotone_2 make_x_monotone_2_object() const { return Make_x_monotone_2(); }

  class Split_2 : private Functor_base {
    friend class Arr_iso_segment_traits_2<Kernel>;
    using Functor_base::Functor_base;

  public:
    /*! splits an \f$x\f$-monotone curve at a point into two subcurves.
     * \param xcv the curve to split.
     * \param p the split point.
     * \param xcv1 Output: the left subcurve (`p` is its right endpoint).
     * \param xcv2 Output: the right subcurve (`p` is its left endpoint).
     * \pre `p` lies on `xcv` but is not one of its endpoints.
     */
    void operator()(const X_monotone_curve_2& xcv, const Point_2& p,
                    X_monotone_curve_2& xcv1, X_monotone_curve_2& xcv2) const {
      CGAL_precondition_code(auto cmp_xy = this->m_traits.compare_xy_2_object());
      CGAL_precondition((this->m_traits.compare_y_at_x_2_object()(p, xcv) == EQUAL) &&
                        (cmp_xy(xcv.left(), p) == SMALLER) && (cmp_xy(xcv.right(), p) == LARGER));
      const X_monotone_curve_2 tmp(p, xcv.right(), xcv.is_vertical(), xcv.is_directed_right());
      xcv1 = X_monotone_curve_2(xcv.left(), p, xcv.is_vertical(), xcv.is_directed_right());
      xcv2 = tmp;
    }
  };

  /*! obtains a `Split_2` functor object. */
  Split_2 split_2_object() const { return Split_2(*this); }

  class Intersect_2 : private Functor_base {
    friend class Arr_iso_segment_traits_2<Kernel>;
    using Functor_base::Functor_base;

  public:
    /*! finds the intersection of two \f$x\f$-monotone curves.
     * \param xcv1 the first curve.
     * \param xcv2 the second curve.
     * \param oi the output iterator; at most one object is inserted.
     * \return the past-the-end output iterator.
     */
    template <typename OutputIterator>
    OutputIterator operator()(const X_monotone_curve_2& xcv1, const X_monotone_curve_2& xcv2,
                              OutputIterator oi) const {
      if (xcv1.is_vertical() == xcv2.is_vertical()) return intersect_parallel(xcv1, xcv2, oi);
      return xcv1.is_vertical() ? intersect_perpendicular(xcv2, xcv1, oi) : intersect_perpendicular(xcv1, xcv2, oi);
    }

  private:
    using Intersection_point = std::pair<Point_2, Multiplicity>;

    /*! intersects a horizontal segment and a vertical segment. */
    template <typename OutputIterator>
    OutputIterator intersect_perpendicular(const X_monotone_curve_2& h, const X_monotone_curve_2& v,
                                           OutputIterator oi) const {
      const Kernel& kernel = this->m_traits;
      auto cmp_x = kernel.compare_x_2_object();
      auto cmp_y = kernel.compare_y_2_object();
      const Comparison_result xl = cmp_x(v.left(), h.left());
      if (xl == SMALLER) return oi;
      const Comparison_result xr = cmp_x(v.left(), h.right());
      if (xr == LARGER) return oi;
      const Comparison_result yb = cmp_y(h.left(), v.left());
      if (yb == SMALLER) return oi;
      const Comparison_result yt = cmp_y(h.left(), v.right());
      if (yt == LARGER) return oi;

      // Reuse an endpoint, if possible, instead of constructing an equal point.
      if (xl == EQUAL) *oi++ = Intersection_point(h.left(), 1);
      else if (xr == EQUAL) *oi++ = Intersection_point(h.right(), 1);
      else if (yb == EQUAL) *oi++ = Intersection_point(v.left(), 1);
      else if (yt == EQUAL) *oi++ = Intersection_point(v.right(), 1);
      else {
        auto x = kernel.compute_x_2_object();
        auto y = kernel.compute_y_2_object();
        *oi++ = Intersection_point(kernel.construct_point_2_object()(x(v.left()), y(h.left())), 1);
      }
      return oi;
    }

    /*! intersects two horizontal segments or two vertical segments. */
    template <typename OutputIterator>
    OutputIterator intersect_parallel(const X_monotone_curve_2& xcv1, const X_monotone_curve_2& xcv2,
                                      OutputIterator oi) const {
      const Kernel& kernel = this->m_traits;
      auto cmp_x = kernel.compare_x_2_object();
      auto cmp_y = kernel.compare_y_2_object();
      const bool is_vert = xcv1.is_vertical();
      if ((is_vert ? cmp_x(xcv1.left(), xcv2.left()) : cmp_y(xcv1.left(), xcv2.left())) != EQUAL) return oi;

      auto cmp = [&](const Point_2& p, const Point_2& q) { return is_vert ? cmp_y(p, q) : cmp_x(p, q); };
      const Point_2& left = (cmp(xcv1.left(), xcv2.left()) == SMALLER) ? xcv2.left() : xcv1.left();
      const Point_2& right = (cmp(xcv1.right(), xcv2.right()) == SMALLER) ? xcv1.right() : xcv2.right();
      const Comparison_result res = cmp(left, right);
      if (res == LARGER) return oi;
      if (res == EQUAL) {
        // The segments share only an endpoint; the multiplicity is undefined.
        *oi++ = Intersection_point(right, 0);
        return oi;
      }

      // Maintain the direction of the segments if they have the same direction;
      // otherwise, the overlap is directed from left to right.
      const bool is_directed_right = xcv1.is_directed_right() || xcv2.is_directed_right();
      *oi++ = X_monotone_curve_2(left, right, is_vert, is_directed_right);
      return oi;
    }
  };

  /*! obtains an `Intersect_2` functor object. */
  Intersect_2 intersect_2_object() const { return Intersect_2(*this); }

  class Are_mergeable_2 : private Functor_base {
    friend class Arr_iso_segment_traits_2<Kernel>;
    using Functor_base::Functor_base;

  public:
    /*! determines whether two \f$x\f$-monotone curves can be merged, that is,
     * whether one extends the other along the same line.
     */
    bool operator()(const X_monotone_curve_2& xcv1, const X_monotone_curve_2& xcv2) const {
      if (xcv1.is_vertical() != xcv2.is_vertical()) return false;
      auto equal = this->m_traits.equal_2_object();
      return equal(xcv1.right(), xcv2.left()) || equal(xcv2.right(), xcv1.left());
    }
  };

  /*! obtains an `Are_mergeable_2` functor object. */
  Are_mergeable_2 are_mergeable_2_object() const { return Are_mergeable_2(*this); }

  class Merge_2 : private Functor_base {
    friend class Arr_iso_segment_traits_2<Kernel>;
    using Functor_base::Functor_base;

  public:
    /*! merges two \f$x\f$-monotone curves into one.
     * \param xcv1 the first curve.
     * \param xcv2 the second curve.
     * \param xcv Output: the merged curve; it has the direction of the left one.
     * \pre the two curves are mergeable.
     */
    void operator()(const X_monotone_curve_2& xcv1, const X_monotone_curve_2& xcv2, X_monotone_curve_2& xcv) const {
      CGAL_precondition(this->m_traits.are_mergeable_2_object()(xcv1, xcv2));
      const bool is_xcv1_left = this->m_traits.equal_2_object()(xcv1.right(), xcv2.left());
      const X_monotone_curve_2& l = is_xcv1_left ? xcv1 : xcv2;
      const X_monotone_curve_2& r = is_xcv1_left ? xcv2 : xcv1;
      xcv = X_monotone_curve_2(l.left(), r.right(), l.is_vertical(), l.is_directed_right());
    }
  };

  /*! obtains a `Merge_2` functor object. */
  Merge_2 merge_2_object() const { return Merge_2(*this); }
  //@}

  /// \name Functor Definitions for Approximation (e.g., for Drawing) and for Construction
  //@{

  class Approximate_2 {
  public:
    using Approximate_number_type = double;
    using Approximate_kernel = CGAL::Simple_cartesian<Approximate_number_type>;
    using Approximate_point_2 = Approximate_kernel::Point_2;

    /*! obtains an approximation of a point coordinate.
     * \pre `i` is either 0 or 1.
     */
    Approximate_number_type operator()(const Point_2& p, int i) const {
      CGAL_precondition((i == 0) || (i == 1));
      return (i == 0) ? CGAL::to_double(p.x()) : CGAL::to_double(p.y());
    }

    /*! obtains an approximation of a point. */
    Approximate_point_2 operator()(const Point_2& p) const
    { return Approximate_point_2(operator()(p, 0), operator()(p, 1)); }

    /*! obtains an approximation of an \f$x\f$-monotone curve. */
    template <typename OutputIterator>
    OutputIterator operator()(const X_monotone_curve_2& xcv, double /* error */,
                              OutputIterator oi, bool l2r = true) const {
      *oi++ = operator()(l2r ? xcv.left() : xcv.right());
      *oi++ = operator()(l2r ? xcv.right() : xcv.left());
      return oi;
    }
  };

  /*! obtains an `Approximate_2` functor object. */
  Approximate_2 approximate_2_object() const { return Approximate_2(); }

  class Construct_x_monotone_curve_2 : private Functor_base {
    friend class Arr_iso_segment_traits_2<Kernel>;
    using Functor_base::Functor_base;

  public:
    using Segment_2 = typename Kernel::Segment_2;

    /*! obtains an \f$x\f$-monotone curve connecting two points.
     * \pre `source` and `target` differ in exactly one coordinate.
     */
    X_monotone_curve_2 operator()(const Point_2& source, const Point_2& target) const {
      const Kernel& kernel = this->m_traits;
      return X_monotone_curve_2(source, target, kernel);
    }

    /*! obtains an \f$x\f$-monotone curve given a kernel segment.
     * \pre `seg` is not degenerate and it is either horizontal or vertical.
     */
    X_monotone_curve_2 operator()(const Segment_2& seg) const {
      const Kernel& kernel = this->m_traits;
      auto ctr_vertex = kernel.construct_vertex_2_object();
      return operator()(ctr_vertex(seg, 0), ctr_vertex(seg, 1));
    }
  };

  /*! obtains a `Construct_x_monotone_curve_2` functor object. */
  Construct_x_monotone_curve_2 construct_x_monotone_curve_2_object() const
  { return Construct_x_monotone_curve_2(*this); }

  using Construct_curve_2 = Construct_x_monotone_curve_2;

  /*! obtains a `Construct_curve_2` functor object. */
  Construct_curve_2 construct_curve_2_object() const { return Construct_curve_2(*this); }
  //@}

  /// \name Functor Definitions for the Boolean Set-Operation Traits
  //@{

  class Trim_2 : private Functor_base {
    friend class Arr_iso_segment_traits_2<Kernel>;
    using Functor_base::Functor_base;

  public:
    /*! trims an \f$x\f$-monotone curve; the direction of the curve is maintained.
     * \pre `src` and `tgt` are distinct and lie on `xcv`.
     */
    X_monotone_curve_2 operator()(const X_monotone_curve_2& xcv, const Point_2& src, const Point_2& tgt) const {
      CGAL_precondition_code(auto cmp_y_at_x = this->m_traits.compare_y_at_x_2_object());
      CGAL_precondition((cmp_y_at_x(src, xcv) == EQUAL) && (cmp_y_at_x(tgt, xcv) == EQUAL));
      const Comparison_result res = this->m_traits.compare_xy_2_object()(src, tgt);
      CGAL_precondition(res != EQUAL);
      return (res == SMALLER) ?
        X_monotone_curve_2(src, tgt, xcv.is_vertical(), xcv.is_directed_right()) :
        X_monotone_curve_2(tgt, src, xcv.is_vertical(), xcv.is_directed_right());
    }
  };

  /*! obtains a `Trim_2` functor object. */
  Trim_2 trim_2_object() const { return Trim_2(*this); }

  class Compare_endpoints_xy_2 {
  public:
    /*! compares the source and the target of an \f$x\f$-monotone curve lexicographically. */
    Comparison_result operator()(const X_monotone_curve_2& xcv) const
    { return xcv.is_directed_right() ? SMALLER : LARGER; }
  };

  /*! obtains a `Compare_endpoints_xy_2` functor object. */
  Compare_endpoints_xy_2 compare_endpoints_xy_2_object() const { return Compare_endpoints_xy_2(); }

  class Construct_opposite_2 {
  public:
    /*! constructs an opposite \f$x\f$-monotone curve (with swapped source and target). */
    X_monotone_curve_2 operator()(const X_monotone_curve_2& xcv) const { return xcv.flip(); }
  };

  /*! obtains a `Construct_opposite_2` functor object. */
  Construct_opposite_2 construct_opposite_2_object() const { return Construct_opposite_2(); }
  //@}

  /// \name Utilities
  //@{

  class Is_in_x_range_2 : private Functor_base {
    friend class Arr_iso_segment_traits_2<Kernel>;
    using Functor_base::Functor_base;

  public:
    /*! determines whether a point is in the \f$x\f$-range of an \f$x\f$-monotone curve. */
    bool operator()(const X_monotone_curve_2& xcv, const Point_2& p) const {
      const Kernel& kernel = this->m_traits;
      auto cmp_x = kernel.compare_x_2_object();
      const Comparison_result res = cmp_x(p, xcv.left());
      if (xcv.is_vertical() || (res != LARGER)) return (res == EQUAL);
      return (cmp_x(p, xcv.right()) != LARGER);
    }
  };

  /*! obtains an `Is_in_x_range_2` functor object. */
  Is_in_x_range_2 is_in_x_range_2_object() const { return Is_in_x_range_2(*this); }
  //@}
};

/*! exports a segment. */
template <typename Kernel, typename OutputStream>
OutputStream& operator<<(OutputStream& os, const Arr_iso_segment_2<Kernel>& seg) {
  os << static_cast<typename Kernel::Segment_2>(seg);
  return os;
}

/*! imports a segment. */
template <typename Kernel, typename InputStream>
InputStream& operator>>(InputStream& is, Arr_iso_segment_2<Kernel>& seg) {
  typename Kernel::Point_2 source(ORIGIN), target(ORIGIN);
  if (is >> source >> target) seg = Arr_iso_segment_2<Kernel>(source, target);
  return is;
}

} // namespace CGAL

#include <CGAL/enable_warnings.h>

#endif
