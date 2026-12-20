#pragma once
#include <string>

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <memory>
#include <type_traits>
#include <vector>

// General helpers used by many files. They do not depend on the snowdrop types.

// Number of elements of a container as an int. (size() is unsigned, so
// `v.size() - 1` on an empty vector would wrap around.)
template <class Container>
inline int32_t count_of(const Container& c) {
  return static_cast<int32_t>(c.size());
}

// Empties a list and frees its memory (clear() keeps the capacity).
template <class List>
inline void free_list(List& list) {
  List().swap(list);
}

// A list that keeps its first N elements inside the object itself and only
// allocates heap memory from element N+1, for short lists of plain values
// (such as the mates of a read). Supports size, [], push_back and copying.
//
// To stay small (it is in every read), the inline elements and the heap
// pointer share the same bytes: while capacity_ == N the elements are inline,
// once it grows past N those bytes hold the pointer to the heap block.
template <class T, int32_t N>
class SmallVec {
  static_assert(std::is_trivially_copyable<T>::value,
                "SmallVec copies its elements with memcpy");
  union {
    T *heap_; // while on_heap()
    alignas(T) unsigned char inline_[N * sizeof(T)]; // otherwise
  };
  int32_t size_ = 0;
  int32_t capacity_ = N;

  bool on_heap() const { return capacity_ > N; }
  T *data() { return on_heap() ? heap_ : reinterpret_cast<T *>(inline_); }
  const T *data() const {
    return on_heap() ? heap_ : reinterpret_cast<const T *>(inline_);
  }

  // Takes over the elements of o and leaves o empty (this must be empty and
  // inline)
  void take(SmallVec& o) {
    if (o.on_heap()) {
      heap_ = o.heap_;
      capacity_ = o.capacity_;
      o.capacity_ = N;
    } else {
      std::memcpy(inline_, o.inline_, o.size_ * sizeof(T));
    }
    size_ = o.size_;
    o.size_ = 0;
  }

 public:
  SmallVec() {}
  SmallVec(const SmallVec& o) { *this = o; }
  SmallVec(SmallVec&& o) noexcept { take(o); }
  ~SmallVec() {
    if (on_heap()) delete[] heap_;
  }

  SmallVec& operator=(const SmallVec& o) {
    if (this == &o) return *this;
    reserve(o.size_);
    std::memcpy(data(), o.data(), o.size_ * sizeof(T));
    size_ = o.size_;
    return *this;
  }
  SmallVec& operator=(SmallVec&& o) noexcept {
    if (this == &o) return *this;
    if (on_heap()) delete[] heap_;
    capacity_ = N;
    take(o);
    return *this;
  }

  // Makes room for n elements (at least doubling, as a vector does)
  void reserve(int32_t n) {
    if (n <= capacity_) return;
    int32_t new_capacity = std::max(n, 2 * capacity_);
    T *bigger = new T[new_capacity];
    std::memcpy(bigger, data(), size_ * sizeof(T));
    if (on_heap()) delete[] heap_;
    heap_ = bigger;
    capacity_ = new_capacity;
  }

  void push_back(T value) { // by value: value may be one of our elements
    if (size_ == capacity_) reserve(size_ + 1);
    data()[size_++] = value;
  }

  int32_t size() const { return size_; }
  bool empty() const { return size_ == 0; }
  T& operator[](int32_t i) { return data()[i]; }
  const T& operator[](int32_t i) const { return data()[i]; }
  T& back() { return data()[size_ - 1]; }
  const T& back() const { return data()[size_ - 1]; }
  T *begin() { return data(); }
  T *end() { return data() + size_; }
  const T *begin() const { return data(); }
  const T *end() const { return data() + size_; }
};

// Index of the element equal to item (neither is less than the other) in a
// vector kept sorted by operator<, or -1 if there is none.
template <class T>
inline int32_t find_sorted(const std::vector<T>& v, const T& item) {
  auto it = std::lower_bound(v.begin(), v.end(), item);
  if (it == v.end() || item < *it) return -1;
  return static_cast<int32_t>(it - v.begin());
}

// Inserts item at its place in a vector kept sorted by operator<.
template <class T>
inline void insert_sorted(std::vector<T>& v, const T& item) {
  v.insert(std::lower_bound(v.begin(), v.end(), item), item);
}

// Pointer to an element for the old three-way compare functions
// (int compare(const void*, const void*)), which take plain pointers.
template <class T>
inline T *compare_arg(T& x) { return &x; }
template <class T>
inline T *compare_arg(std::unique_ptr<T>& x) { return x.get(); }
template <class T>
inline T *compare_arg(T *&x) { return x; }

// Sorts v with a three-way compare function (negative: first goes before
// second). Elements the function considers equal keep their original order.
template <class T>
inline void sort_by(std::vector<T>& v,
                    int32_t (*compare)(const void *, const void *)) {
  std::stable_sort(v.begin(), v.end(), [compare](const T& a, const T& b) {
    return compare(compare_arg(const_cast<T&>(a)),
                   compare_arg(const_cast<T&>(b))) < 0;
  });
}

namespace snowdrop {
  int32_t find_root(const std::vector<int32_t>& parent, int32_t x);

  bool erase_value(std::vector<int32_t>& v, int32_t value);

  void insert_sorted_unique(std::vector<int32_t>& v, int32_t value);

  bool is_mitochondrial(const std::string& sequence_name);
} // namespace snowdrop
