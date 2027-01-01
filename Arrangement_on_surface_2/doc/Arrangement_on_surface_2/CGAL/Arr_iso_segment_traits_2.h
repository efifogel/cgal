namespace CGAL {

/*! \ingroup PkgArrangementOnSurface2TraitsClasses
 *
 * The traits class `Arr_iso_segment_traits_2` is a model of the `AosTraits_2`
 * concept, which allows the construction and maintenance of arrangements of
 * axis-parallel line segments, that is, segments that are either horizontal or
 * vertical.
 *
 * The intersection point of a vertical segment and a horizontal segment takes
 * its \f$x\f$-coordinate from the former and its \f$y\f$-coordinate from the
 * latter. Thus, every coordinate of every vertex of the arrangement is a
 * coordinate of an input endpoint, and all predicates amount to comparisons of
 * coordinates. As a consequence, the operations are exact even if the kernel
 * does not support exact constructions, provided that the coordinates of the
 * input endpoints are represented exactly. If no type is provided for the kernel
 * template parameter, then `Exact_predicates_inexact_constructions_kernel` is
 * used. When all input segments are axis parallel, using this traits class is
 * more efficient than using `Arr_segment_traits_2`.
 *
 * The traits class is not a model of the concept `AosLandmarkTraits_2`, because
 * the landmarks point-location strategy connects pairs of points with
 * segments that are, in general, not axis parallel. Use a different
 * point-location strategy, such as `Arr_walk_along_line_point_location` or
 * `Arr_trapezoid_ric_point_location`, instead.
 *
 * The `Are_mergeable_2` operation does not require that the input curves have
 * the same direction; the merged curve has the direction of the left one.
 *
 * \cgalModels{AosTraits_2,AosApproximateTraits_2,AosApproximatePointTraits_2,AosDirectionalXMonotoneTraits_2}
 *
 * \sa `Arr_segment_traits_2<Kernel>`
 */
template <typename Kernel = Exact_predicates_inexact_constructions_kernel>
class Arr_iso_segment_traits_2 : public Kernel {
public:
  /// \name Types
  /// @{

  /// the segment type.
  typedef typename Kernel::Segment_2            Segment_2;

  /// the point type.
  typedef typename Kernel::Point_2              Point_2;

  /// @}

  /*! The `X_monotone_curve_2` class nested within the traits class is used to
   * represent axis-parallel segments. It is convertible to `Segment_2`.
   */
  class X_monotone_curve_2 {
  public:
    /// \name Creation
    /// @{

    /*! constructs default. */
    X_monotone_curve_2();

    /*! constructs a segment directed from `source` to `target`.
     * \pre `source` and `target` differ in exactly one coordinate.
     */
    X_monotone_curve_2(const Point_2& source, const Point_2& target);

    /*! constructs a segment from a kernel segment.
     * \pre `seg` is not degenerate and it is either horizontal or vertical.
     */
    X_monotone_curve_2(const Segment_2& seg);

    /// @}

    /// \name Access Functions
    /// @{

    /// obtains the (lexicographically) left endpoint.
    const Point_2& left() const;

    /// obtains the (lexicographically) right endpoint.
    const Point_2& right() const;

    /// obtains the source point.
    const Point_2& source() const;

    /// obtains the target point.
    const Point_2& target() const;

    /// determines whether the segment is vertical.
    bool is_vertical() const;

    /// determines whether the segment is directed lexicographically from left to right.
    bool is_directed_right() const;

    /// @}
  };

  /// The curve type.
  typedef X_monotone_curve_2                    Curve_2;

  /*! \class Trim_2
   * A functor for trimming curves.
   */
  class Trim_2 {
  public:
    /*! trims the given segment to the portion between `src` and `tgt`; the
     * direction of the segment is maintained.
     * \param xcv The segment.
     * \param src An endpoint of the trimmed segment.
     * \param tgt The other endpoint of the trimmed segment.
     * \pre `src` and `tgt` are distinct and lie on `xcv`.
     */
    X_monotone_curve_2 operator()(const X_monotone_curve_2& xcv, const Point_2& src, const Point_2& tgt) const;
  };

  /// \name Accessing Functor Objects
  /// @{

  /*! obtains a `Trim_2` functor. */
  Trim_2 trim_2_object() const;

  /// @}

}; // end Arr_iso_segment_traits_2

} // end namespace CGAL
