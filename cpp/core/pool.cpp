#include "core/pool.hpp"
#include "core/threads.hpp"

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <deque>
#include <exception>
#include <mutex>
#include <thread>
#include <vector>

#include "core/deadline.hpp"

namespace wolfsymb {

namespace {

thread_local bool in_pool = false;

class Pool {
public:
    static Pool& get() {
        static Pool* p = new Pool();  // never destroyed: workers may outlive static destructors
        return *p;
    }
    void submit(std::function<void()> f) {
        {
            std::lock_guard<std::mutex> lock(mu_);
            ensure_workers_locked();
            q_.push_back(std::move(f));
        }
        cv_.notify_one();
    }

private:
    Pool() = default;
    void ensure_workers_locked() {
        size_t want = (size_t)std::max(1u, std::thread::hardware_concurrency());
        while (workers_ < want) {
            std::thread([this] { loop(); }).detach();
            ++workers_;
        }
    }
    void loop() {
        in_pool = true;
        while (true) {
            std::function<void()> f;
            {
                std::unique_lock<std::mutex> lock(mu_);
                cv_.wait(lock, [this] { return !q_.empty(); });
                f = std::move(q_.front());
                q_.pop_front();
            }
            f();
        }
    }
    std::mutex mu_;
    std::condition_variable cv_;
    std::deque<std::function<void()>> q_;
    size_t workers_ = 0;
};

}  // namespace

// At most cap, the thread setting (set_threads) and the hardware threads.
int pool_width(int cap) {
    unsigned w = std::min<unsigned>((unsigned)std::max(1, cap), (unsigned)std::max(1, get_threads()));
    return (int)std::min<unsigned>(w, std::max(1u, std::thread::hardware_concurrency()));
}

void parallel_for(int nthreads, const std::function<void(int worker)>& body) {
    if (nthreads <= 1 || in_pool) {
        for (int w = 0; w < std::max(1, nthreads); ++w) body(w);
        return;
    }
    CancelToken token = cancel_token();
    std::mutex mu;
    std::condition_variable done;
    int remaining = nthreads - 1;
    std::exception_ptr first;
    for (int w = 1; w < nthreads; ++w)
        Pool::get().submit([&, w] {
            std::exception_ptr err;
            try {
                WorkerScope scope(token);
                body(w);
            } catch (...) {
                err = std::current_exception();
            }
            std::lock_guard<std::mutex> lock(mu);
            if (err && !first) first = err;
            if (--remaining == 0) done.notify_one();
        });
    std::exception_ptr mine;
    try {
        body(0);
    } catch (...) {
        mine = std::current_exception();
    }
    std::unique_lock<std::mutex> lock(mu);
    done.wait(lock, [&] { return remaining == 0; });
    if (mine) std::rethrow_exception(mine);
    if (first) std::rethrow_exception(first);
}

}  // namespace wolfsymb
