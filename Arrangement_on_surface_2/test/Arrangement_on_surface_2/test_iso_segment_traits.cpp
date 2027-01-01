//! \file test/Arrangement_on_surface_2/test_iso_segment_traits.cpp
// Testing Arr_iso_segment_traits_2 against Arr_segment_traits_2.

#include <algorithm>
#include <functional>
#include <iostream>
#include <iterator>
#include <random>
#include <sstream>
#include <utility>
#include <variant>
#include <vector>

#include <CGAL/Arr_default_overlay_traits.h>
#include <CGAL/Arr_extended_dcel.h>
#include <CGAL/Arr_iso_segment_traits_2.h>
#include <CGAL/Arr_overlay_2.h>
#include <CGAL/Arr_segment_traits_2.h>
#include <CGAL/Arr_walk_along_line_point_location.h>
#include <CGAL/Arrangement_2.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Exact_rational.h>
#include <CGAL/Simple_cartesian.h>

using Coords = std::pair<double, double>;
using Seg = std::pair<Coords, Coords>;
using Segs = std::vector<Seg>;

using Epeck = CGAL::Exact_predicates_exact_constructions_kernel;
using Reference_traits = CGAL::Arr_segment_traits_2<Epeck>;

int num_errors = 0;

#define CHECK(cond) \
  do { if (! (cond)) { std::cerr << "ERROR: line " << __LINE__ << ": " << #cond << std::endl; ++num_errors; } } while (0)

template <typename Traits>
typename Traits::Point_2 make_point(const Coords& p) { return typename Traits::Point_2(p.first, p.second); }

template <typename Traits>
typename Traits::X_monotone_curve_2 make_segment(const Traits& traits, const Seg& s) {
  return traits.construct_x_monotone_curve_2_object()(make_point<Traits>(s.first), make_point<Traits>(s.second));
}

template <typename Point>
Coords coords(const Point& p) { return Coords(CGAL::to_double(p.x()), CGAL::to_double(p.y())); }

// A segment is represented by its directed endpoints.
template <typename Xcv>
Seg seg(const Xcv& xcv) { return Seg(coords(xcv.source()), coords(xcv.target())); }

// Intersect two segments; a point is represented by a degenerate segment.
template <typename Traits>
std::vector<std::pair<Seg, std::size_t>> intersect(const Traits& traits, const Seg& s1, const Seg& s2) {
  using Point = typename Traits::Point_2;
  using Xcv = typename Traits::X_monotone_curve_2;
  using Intersection_point = std::pair<Point, typename Traits::Multiplicity>;
  std::vector<std::variant<Intersection_point, Xcv>> objs;
  traits.intersect_2_object()(make_segment(traits, s1), make_segment(traits, s2), std::back_inserter(objs));
  std::vector<std::pair<Seg, std::size_t>> res;
  for (const auto& obj : objs) {
    if (const auto* ip = std::get_if<Intersection_point>(&obj))
      res.emplace_back(Seg(coords(ip->first), coords(ip->first)), ip->second);
    else res.emplace_back(seg(std::get<Xcv>(obj)), 1000);
  }
  return res;
}

template <typename Traits>
void test_functors() {
  Traits t;
  Reference_traits r;
  using Xcv = typename Traits::X_monotone_curve_2;
  using Rxcv = Reference_traits::X_monotone_curve_2;

  // All directed axis-parallel segments of a grid.
  const int n = 4;
  std::vector<Coords> points;
  for (int x = 0; x < n; ++x) for (int y = 0; y < n; ++y) points.emplace_back(x, y);
  Segs segs;
  for (const auto& p : points)
    for (const auto& q : points)
      if ((p.first == q.first) != (p.second == q.second)) segs.emplace_back(p, q);

  for (const auto& s : segs) {
    const Xcv xcv = make_segment(t, s);
    const Rxcv rxcv = make_segment(r, s);
    CHECK(seg(xcv) == s);
    CHECK(coords(t.construct_min_vertex_2_object()(xcv)) == coords(rxcv.left()));
    CHECK(coords(t.construct_max_vertex_2_object()(xcv)) == coords(rxcv.right()));
    CHECK(t.is_vertical_2_object()(xcv) == rxcv.is_vertical());
    CHECK(t.compare_endpoints_xy_2_object()(xcv) == r.compare_endpoints_xy_2_object()(rxcv));
    CHECK(seg(t.construct_opposite_2_object()(xcv)) == Seg(s.second, s.first));
    CHECK(xcv.bbox() == rxcv.bbox());
    std::stringstream ss;
    ss << xcv;
    Xcv xcv_in;
    ss >> xcv_in;
    CHECK(seg(xcv_in) == s);

    for (const auto& c : points) {
      const auto p = make_point<Traits>(c);
      const auto rp = make_point<Reference_traits>(c);
      const bool in_range = r.is_in_x_range_2_object()(rxcv, rp);
      CHECK(t.is_in_x_range_2_object()(xcv, p) == in_range);
      if (! in_range) continue;
      const auto res = r.compare_y_at_x_2_object()(rp, rxcv);
      CHECK(t.compare_y_at_x_2_object()(p, xcv) == res);
      if ((res != CGAL::EQUAL) || (c == s.first) || (c == s.second)) continue;
      Xcv c1, c2;
      Rxcv rc1, rc2;
      t.split_2_object()(xcv, p, c1, c2);
      r.split_2_object()(rxcv, rp, rc1, rc2);
      CHECK((seg(c1) == seg(rc1)) && (seg(c2) == seg(rc2)));
      CHECK(t.are_mergeable_2_object()(c1, c2) && t.are_mergeable_2_object()(c2, c1));
      Xcv merged;
      t.merge_2_object()(c2, c1, merged);
      CHECK(seg(merged) == s);
      Xcv in_place = xcv;
      t.split_2_object()(in_place, p, in_place, c2);
      CHECK((seg(in_place) == seg(rc1)) && (seg(c2) == seg(rc2)));
      CHECK(seg(t.trim_2_object()(xcv, p, xcv.target())) == Seg(c, s.second));
      CHECK(seg(t.trim_2_object()(xcv, xcv.target(), p)) == Seg(c, s.second));
    }
  }

  for (const auto& s1 : segs) {
    const Xcv xcv1 = make_segment(t, s1);
    const Rxcv rxcv1 = make_segment(r, s1);
    for (const auto& s2 : segs) {
      const Xcv xcv2 = make_segment(t, s2);
      const Rxcv rxcv2 = make_segment(r, s2);
      CHECK(t.equal_2_object()(xcv1, xcv2) == r.equal_2_object()(rxcv1, rxcv2));
      const auto xections = intersect(r, s1, s2);
      CHECK(intersect(t, s1, s2) == xections);
      CHECK(t.do_intersect_2_object()(xcv1, xcv2) == ! xections.empty());
      CHECK(t.do_intersect_2_object()(xcv1, xcv2, false) == r.do_intersect_2_object()(rxcv1, rxcv2, false));
      CHECK(t.are_mergeable_2_object()(xcv1, xcv2) == r.are_mergeable_2_object()(rxcv1, rxcv2));

      // Compare next to a common point.
      if (xections.empty()) continue;
      for (const auto& c : {xections.front().first.first, xections.front().first.second}) {
        const auto p = make_point<Traits>(c);
        const auto rp = make_point<Reference_traits>(c);
        const Coords l1 = coords(rxcv1.left()), l2 = coords(rxcv2.left());
        const Coords r1 = coords(rxcv1.right()), r2 = coords(rxcv2.right());
        if ((l1 < c) && (l2 < c))
          CHECK(t.compare_y_at_x_left_2_object()(xcv1, xcv2, p) == r.compare_y_at_x_left_2_object()(rxcv1, rxcv2, rp));
        if ((c < r1) && (c < r2))
          CHECK(t.compare_y_at_x_right_2_object()(xcv1, xcv2, p) == r.compare_y_at_x_right_2_object()(rxcv1, rxcv2, rp));
      }
    }
  }
}

// Random segments whose coordinates are, in general, not integers.
Segs random_segments(std::mt19937& gen, int n, int range) {
  std::uniform_int_distribution<int> coord(0, range);
  auto c = [&]() { return coord(gen) / 10.0; };
  Segs segs;
  while (static_cast<int>(segs.size()) < n) {
    const double a = c(), b1 = c(), b2 = c();
    if (b1 == b2) continue;
    if (gen() % 2) segs.emplace_back(Coords(a, b1), Coords(a, b2));
    else segs.emplace_back(Coords(b1, a), Coords(b2, a));
  }
  return segs;
}

template <typename Arrangement>
void construct(const Segs& segs, Arrangement& arr, bool aggregate = true) {
  std::vector<typename Arrangement::X_monotone_curve_2> xcvs;
  for (const auto& s : segs) xcvs.push_back(make_segment(*arr.geometry_traits(), s));
  if (aggregate) CGAL::insert(arr, xcvs.begin(), xcvs.end());
  else for (const auto& xcv : xcvs) CGAL::insert(arr, xcv);
}

// The sorted vertices and edges of an arrangement, and the faces, each given by
// its data and its numbers of boundary edges and of inner boundaries.
struct Signature {
  std::vector<Coords> vertices;
  Segs edges;
  std::vector<std::vector<std::size_t>> faces;
  bool operator==(const Signature& other) const
  { return (vertices == other.vertices) && (edges == other.edges) && (faces == other.faces); }
};

template <typename Arrangement>
Signature signature(const Arrangement& arr) {
  Signature sig;
  for (auto v : arr.vertex_handles()) sig.vertices.push_back(coords(v->point()));
  for (auto e : arr.edge_handles()) sig.edges.emplace_back(coords(e->curve().left()), coords(e->curve().right()));
  for (auto f : arr.face_handles()) {
    std::size_t outer = 0, inner = 0;
    if (f->has_outer_ccb()) {
      auto curr = f->outer_ccb();
      do ++outer; while (++curr != f->outer_ccb());
    }
    for (auto it = f->inner_ccbs_begin(); it != f->inner_ccbs_end(); ++it) {
      auto curr = *it;
      do ++inner; while (++curr != *it);
    }
    sig.faces.push_back({static_cast<std::size_t>(f->data()), outer, inner, f->number_of_inner_ccbs()});
  }
  std::sort(sig.vertices.begin(), sig.vertices.end());
  std::sort(sig.edges.begin(), sig.edges.end());
  std::sort(sig.faces.begin(), sig.faces.end());
  return sig;
}

template <typename Traits>
using Face_arrangement = CGAL::Arrangement_2<Traits, CGAL::Arr_face_extended_dcel<Traits, int>>;

template <typename Arrangement>
void set_face_data(Arrangement& arr, int factor) {
  for (auto f : arr.face_handles()) {
    int degree = 0;
    if (f->has_outer_ccb()) {
      auto curr = f->outer_ccb();
      do ++degree; while (++curr != f->outer_ccb());
    }
    f->set_data(factor * degree);
  }
}

template <typename Traits>
Signature overlay_signature(const Segs& segs1, const Segs& segs2) {
  using Arrangement = Face_arrangement<Traits>;
  Arrangement arr1, arr2, arr;
  construct(segs1, arr1);
  construct(segs2, arr2);
  set_face_data(arr1, 1);
  set_face_data(arr2, 1000);
  CGAL::Arr_face_overlay_traits<Arrangement, Arrangement, Arrangement, std::plus<int>> overlay_traits;
  CGAL::overlay(arr1, arr2, arr, overlay_traits);
  CHECK(arr.is_valid());
  return signature(arr);
}

template <typename Traits>
void test_arrangements() {
  std::mt19937 gen(0);
  // The smaller the range, the more degenerate the input.
  for (int range : {5, 10, 40, 1000}) {
    for (int i = 0; i < 8; ++i) {
      const Segs segs1 = random_segments(gen, 25, range);
      const Segs segs2 = random_segments(gen, 25, range);

      Face_arrangement<Reference_traits> ref;
      construct(segs1, ref);
      for (bool aggregate : {true, false}) {
        Face_arrangement<Traits> arr;
        construct(segs1, arr, aggregate);
        CHECK(arr.is_valid());
        if (aggregate) set_face_data(ref, 1);
        set_face_data(arr, 1);
        CHECK(signature(arr) == signature(ref));
      }
      CHECK(overlay_signature<Traits>(segs1, segs2) == overlay_signature<Reference_traits>(segs1, segs2));
    }
  }
}

template <typename Traits>
void test_modifications() {
  using Arrangement = CGAL::Arrangement_2<Traits>;
  Arrangement arr;
  construct({{{0, 0}, {4, 0}}, {{4, 0}, {4, 4}}, {{4, 4}, {0, 4}}, {{0, 4}, {0, 0}}, {{2, 0}, {2, 4}}}, arr);
  CHECK((arr.number_of_vertices() == 6) && (arr.number_of_edges() == 7) && (arr.number_of_faces() == 3));

  CGAL::Arr_walk_along_line_point_location<Arrangement> pl(arr);
  using Halfedge_const_handle = typename Arrangement::Halfedge_const_handle;
  using Face_const_handle = typename Arrangement::Face_const_handle;
  const auto obj1 = pl.locate(make_point<Traits>({2, 1}));
  const auto* he = std::get_if<Halfedge_const_handle>(&obj1);
  CHECK((he != nullptr) && (*he)->curve().is_vertical());
  const auto obj2 = pl.locate(make_point<Traits>({1, 1}));
  const auto* f = std::get_if<Face_const_handle>(&obj2);
  CHECK((f != nullptr) && ! (*f)->is_unbounded());

  // Remove the middle segment; its endpoints become redundant.
  if (he != nullptr) CGAL::remove_edge(arr, arr.non_const_handle(*he));
  CHECK((arr.number_of_vertices() == 4) && (arr.number_of_edges() == 4) && (arr.number_of_faces() == 2));
  CHECK(arr.is_valid());
}

template <typename Kernel>
void test(const char* name) {
  using Traits = CGAL::Arr_iso_segment_traits_2<Kernel>;
  const int before = num_errors;
  test_functors<Traits>();
  test_arrangements<Traits>();
  test_modifications<Traits>();
  std::cout << name << ": " << ((num_errors == before) ? "passed" : "failed") << std::endl;
}

int main() {
  test<CGAL::Exact_predicates_inexact_constructions_kernel>("Epick");
  test<Epeck>("Epeck");
  test<CGAL::Simple_cartesian<double>>("Simple_cartesian<double>");
  test<CGAL::Simple_cartesian<CGAL::Exact_rational>>("Simple_cartesian<Exact_rational>");
  return (num_errors == 0) ? 0 : 1;
}
