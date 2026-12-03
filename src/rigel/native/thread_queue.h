// thread_queue.h — BoundedQueue<T>: a mutex-guarded queue with backpressure and abort, the scan's hand-off between its
// reader, its workers and the main thread.

#pragma once

#include <condition_variable>
#include <cstdint>
#include <deque>
#include <mutex>
#include <stdexcept>

namespace rigel {

// ================================================================
// BoundedQueue — bounded queue with backpressure + abort
// ================================================================

template <typename T>
class BoundedQueue {
    std::deque<T> items_;
    mutable std::mutex mutex_;
    std::condition_variable not_empty_;
    std::condition_variable not_full_;
    size_t capacity_;
    bool closed_ = false;
    bool aborted_ = false;

public:
    explicit BoundedQueue(size_t capacity) : capacity_(capacity) {
        if (capacity_ == 0) {
            throw std::invalid_argument("BoundedQueue: capacity must be >= 1");
        }
    }

    /// Producer: push an item, blocking if queue is full.
    /// Returns false if the queue has been aborted.
    bool push(T item) {
        std::unique_lock<std::mutex> lock(mutex_);
        not_full_.wait(lock, [this] {
            return items_.size() < capacity_ || aborted_;
        });
        if (aborted_) return false;
        items_.push_back(std::move(item));
        not_empty_.notify_one();
        return true;
    }

    /// Producer: signal no more items will be pushed.
    void close() {
        std::unique_lock<std::mutex> lock(mutex_);
        closed_ = true;
        not_empty_.notify_all();
    }

    /// Consumer: pop an item. Returns false when queue is
    /// (closed AND empty) or aborted.
    bool pop(T& item) {
        std::unique_lock<std::mutex> lock(mutex_);
        not_empty_.wait(lock, [this] {
            return !items_.empty() || closed_ || aborted_;
        });
        if (aborted_ || items_.empty()) return false;
        item = std::move(items_.front());
        items_.pop_front();
        not_full_.notify_one();
        return true;
    }

    /// Abort: wake all blocked threads immediately. All subsequent
    /// push()/pop() calls return false. Used for error propagation
    /// to prevent deadlocks when one side throws an exception.
    void abort() {
        std::unique_lock<std::mutex> lock(mutex_);
        aborted_ = true;
        not_empty_.notify_all();
        not_full_.notify_all();
    }

    bool is_aborted() const {
        std::lock_guard<std::mutex> lock(mutex_);
        return aborted_;
    }
};

}  // namespace rigel
