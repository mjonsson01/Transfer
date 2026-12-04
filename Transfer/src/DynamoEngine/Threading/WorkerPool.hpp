// File: Transfer/src/DynamoEngine/Threading/WorkerPool.hpp

#pragma once

// Standard Library Imports
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <mutex>
#include <thread>
#include <vector>

namespace DynamoEngine
{
// Helper threads that run one loop at a time, split into chunks. runInChunks gives each thread (the helpers and the
// calling thread) one chunk of the loop's items and returns once every chunk is done.
// Only for loops whose items don't affect each other (each item reads and writes only its own data): the result is
// then the same however the items are split, so it never depends on how many threads there are.
class WorkerPool
{
  public:
    // A job runs the loop's items begin to end - 1
    using ChunkJob = std::function<void(size_t begin, size_t end)>;

    // Fewer items than this per chunk: the calling thread runs the whole loop (waking the helpers would cost more)
    static constexpr size_t MIN_ITEMS_PER_CHUNK = 4096;

    // `helper_thread_count`: threads started besides the calling thread (0 = every loop runs on the calling thread)
    explicit WorkerPool(int helper_thread_count);
    ~WorkerPool(); // stops the helpers and waits for them to finish

    // Threads can't be copied, so neither can the pool
    WorkerPool(const WorkerPool&) = delete;
    WorkerPool& operator=(const WorkerPool&) = delete;

    // Runs `job` over items 0 to item_count - 1, one chunk per thread, and returns when every chunk is done
    void runInChunks(size_t item_count, const ChunkJob& job);

    // The helpers plus the calling thread
    int threadCount() const { return static_cast<int>(m_helpers.size()) + 1; }

  private:
    // Each helper's loop: wait for a job, run its chunk, report it done
    void runHelper(int helper_index);
    // Chunk `chunk_index` of `chunk_count` equal chunks covers items begin_out to end_out - 1
    static void chunkRange(size_t item_count, int chunk_index, int chunk_count, size_t& begin_out, size_t& end_out);

    std::vector<std::thread> m_helpers;
    std::mutex m_mutex;                    // guards every member below
    std::condition_variable m_job_posted;  // wakes the helpers for a new job, or to stop
    std::condition_variable m_chunks_done; // wakes the calling thread when the last helper chunk is done
    const ChunkJob* m_job = nullptr;       // the job being run (it belongs to the caller of runInChunks)
    size_t m_item_count = 0;
    int m_chunk_count = 0;        // chunks of the current job: chunk 0 is the calling thread's, chunk h + 1 helper h's
    uint64_t m_job_number = 0;    // goes up by one per job, so a helper can tell a new job from one it already saw
    int m_helper_chunks_left = 0; // helper chunks of the current job that aren't done yet
    bool m_stopping = false;
};
} // namespace DynamoEngine
