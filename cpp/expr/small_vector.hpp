// A vector with N elements of inline storage, for short-lived work lists of the kernel (a product's factors by
// base, a differentiation stack): no allocation until it outgrows N. Only what those callers use: push/pop at the
// back, indexing, iteration, reserve. Elements must be movable; the order of elements is that of std::vector.
#pragma once

#include <cstddef>
#include <new>
#include <utility>

namespace wolfsymb {

template <class T, size_t N>
class SmallVector {
public:
    SmallVector() = default;
    SmallVector(const SmallVector&) = delete;
    SmallVector& operator=(const SmallVector&) = delete;
    ~SmallVector() {
        clear();
        if (data_ != inline_data()) ::operator delete(data_);
    }

    size_t size() const { return size_; }
    bool empty() const { return size_ == 0; }
    T* begin() { return data_; }
    T* end() { return data_ + size_; }
    const T* begin() const { return data_; }
    const T* end() const { return data_ + size_; }
    T& operator[](size_t i) { return data_[i]; }
    const T& operator[](size_t i) const { return data_[i]; }
    T& back() { return data_[size_ - 1]; }

    void reserve(size_t n) {
        if (n > cap_) grow(n);
    }
    template <class... A>
    T& emplace_back(A&&... a) {
        if (size_ == cap_) grow(2 * cap_);
        T* p = new (data_ + size_) T(std::forward<A>(a)...);
        ++size_;
        return *p;
    }
    void push_back(const T& v) { emplace_back(v); }
    void push_back(T&& v) { emplace_back(std::move(v)); }
    void pop_back() { data_[--size_].~T(); }
    void clear() {
        while (size_) pop_back();
    }

private:
    T* inline_data() { return reinterpret_cast<T*>(storage_); }
    void grow(size_t n) {
        T* p = static_cast<T*>(::operator new(n * sizeof(T)));
        for (size_t i = 0; i < size_; ++i) {
            new (p + i) T(std::move(data_[i]));
            data_[i].~T();
        }
        if (data_ != inline_data()) ::operator delete(data_);
        data_ = p;
        cap_ = n;
    }

    alignas(T) unsigned char storage_[N * sizeof(T)];
    T* data_ = reinterpret_cast<T*>(storage_);
    size_t size_ = 0, cap_ = N;
};

}  // namespace wolfsymb
