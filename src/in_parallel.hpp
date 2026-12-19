#pragma once
#include <algorithm>
#include <atomic>
#include <exception>
#include <thread>
#include <vector>

namespace aero::detail {
// Calls work(0) to work(count - 1) on as many threads as the machine has. Each call
// owns its own result, so the answer does not depend on the number of threads.
template <class Work> void in_parallel(int count, Work work) {
    const int threads = std::clamp(static_cast<int>(std::thread::hardware_concurrency()), 1, std::max(count, 1));
    std::atomic<int> next{0};
    std::vector<std::exception_ptr> errors(threads);
    {
        std::vector<std::jthread> pool;
        for (int t = 0; t < threads; ++t)
            pool.emplace_back([&, t] {
                try {
                    for (int k = next++; k < count; k = next++) work(k);
                } catch (...) {
                    errors[t] = std::current_exception();
                }
            });
    }
    for (const auto& e : errors) if (e) std::rethrow_exception(e);
}
}  // namespace aero::detail
