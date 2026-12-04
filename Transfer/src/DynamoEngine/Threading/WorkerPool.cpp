// File: Transfer/src/DynamoEngine/Threading/WorkerPool.cpp

#include "DynamoEngine/Threading/WorkerPool.hpp"

#include <algorithm>

namespace DynamoEngine
{
WorkerPool::WorkerPool(int helper_thread_count)
{
    for (int helper_index = 0; helper_index < helper_thread_count; ++helper_index)
    {
        // std::thread starts running runHelper(helper_index) on `this` pool right away, on a new thread
        m_helpers.push_back(std::thread(&WorkerPool::runHelper, this, helper_index));
    }
}

WorkerPool::~WorkerPool()
{
    {
        std::lock_guard<std::mutex> lock(m_mutex);
        m_stopping = true;
    }
    m_job_posted.notify_all();
    for (std::thread& helper : m_helpers)
    {
        helper.join(); // waits until the helper has left runHelper
    }
}

void WorkerPool::chunkRange(size_t item_count, int chunk_index, int chunk_count, size_t& begin_out, size_t& end_out)
{
    begin_out = item_count * static_cast<size_t>(chunk_index) / static_cast<size_t>(chunk_count);
    end_out = item_count * static_cast<size_t>(chunk_index + 1) / static_cast<size_t>(chunk_count);
}

void WorkerPool::runInChunks(size_t item_count, const ChunkJob& job)
{
    const size_t chunks_worth_waking_for = item_count / MIN_ITEMS_PER_CHUNK;
    const int chunk_count = static_cast<int>(std::min(static_cast<size_t>(threadCount()), chunks_worth_waking_for));
    if (chunk_count <= 1)
    {
        job(0, item_count);
        return;
    }

    {
        std::lock_guard<std::mutex> lock(m_mutex);
        m_job = &job;
        m_item_count = item_count;
        m_chunk_count = chunk_count;
        m_helper_chunks_left = chunk_count - 1;
        m_job_number += 1;
    }
    m_job_posted.notify_all();

    // The calling thread runs chunk 0 while the helpers run theirs
    size_t begin = 0;
    size_t end = 0;
    chunkRange(item_count, 0, chunk_count, begin, end);
    job(begin, end);

    std::unique_lock<std::mutex> lock(m_mutex);
    while (m_helper_chunks_left > 0)
    {
        m_chunks_done.wait(lock); // unlocks while waiting, locks again on waking
    }
    m_job = nullptr;
}

void WorkerPool::runHelper(int helper_index)
{
    uint64_t last_job_seen = 0;
    while (true)
    {
        const ChunkJob* job = nullptr;
        size_t item_count = 0;
        int chunk_count = 0;
        {
            std::unique_lock<std::mutex> lock(m_mutex);
            while (!m_stopping && m_job_number == last_job_seen)
            {
                m_job_posted.wait(lock); // unlocks while waiting, locks again on waking
            }
            if (m_stopping)
            {
                return;
            }
            last_job_seen = m_job_number;
            job = m_job;
            item_count = m_item_count;
            chunk_count = m_chunk_count;
        }

        const int chunk_index = helper_index + 1; // chunk 0 is the calling thread's
        if (chunk_index >= chunk_count)
        {
            continue; // this job has fewer chunks than there are threads: nothing for this helper
        }
        size_t begin = 0;
        size_t end = 0;
        chunkRange(item_count, chunk_index, chunk_count, begin, end);
        (*job)(begin, end);

        bool was_last_chunk = false;
        {
            std::lock_guard<std::mutex> lock(m_mutex);
            m_helper_chunks_left -= 1;
            was_last_chunk = (m_helper_chunks_left == 0);
        }
        if (was_last_chunk)
        {
            m_chunks_done.notify_one();
        }
    }
}
} // namespace DynamoEngine
