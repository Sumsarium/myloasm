// C ABI wrapper around NVIDIA GenomeWorks cudapoa for myloasm's --gpu-polish.
// Each call runs a list of POA windows on the GPU across several CUDA streams and reports
// every successful consensus through a callback. Failed windows get no callback; the
// caller computes those on the CPU.
#include <claraparabricks/genomeworks/cudapoa/batch.hpp>
#include <claraparabricks/genomeworks/cudapoa/cudapoa.hpp>
#include <cuda_runtime_api.h>

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <memory>
#include <mutex>
#include <thread>
#include <vector>

using namespace claraparabricks::genomeworks::cudapoa;

typedef void (*mylo_gpupoa_cb)(void* ctx, size_t win, const char* cons, size_t len);

namespace {
struct Worker {
    cudaStream_t stream = nullptr;
    std::unique_ptr<Batch> batch;
};
struct Handle {
    std::vector<Worker> workers;
    std::mutex call_mutex;
};
} // namespace

extern "C" void* mylo_gpupoa_create(int n_streams, int band_mode, int band_width, int match, int mismatch, int gap,
                                    double mem_fraction) {
    int count = 0;
    if (cudaGetDeviceCount(&count) != cudaSuccess || count == 0) return nullptr;
    if (cudaSetDevice(0) != cudaSuccess) return nullptr;
    // Sleep instead of spin while waiting on the GPU: polishing overlaps CPU work with GPU
    // calls, and spinning host threads would take cores away from it. Fails harmlessly if
    // a context already exists.
    if (cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync) != cudaSuccess) cudaGetLastError();
    size_t free_mem = 0, total = 0;
    if (cudaMemGetInfo(&free_mem, &total) != cudaSuccess) return nullptr;
    n_streams = std::max(1, n_streams);
    int64_t mem_per_batch = int64_t(mem_fraction * double(free_mem) / n_streams);
    BatchConfig cfg(1024, 100, band_width, BandMode(band_mode));
    auto h = new Handle();
    try {
        for (int i = 0; i < n_streams; i++) {
            Worker w;
            if (cudaStreamCreate(&w.stream) != cudaSuccess) throw 1;
            w.batch = create_batch(0, w.stream, mem_per_batch, OutputType::consensus, cfg, int16_t(gap), int16_t(mismatch),
                                   int16_t(match));
            h->workers.push_back(std::move(w));
        }
    } catch (...) {
        for (auto& w : h->workers) { w.batch.reset(); if (w.stream) cudaStreamDestroy(w.stream); }
        delete h;
        return nullptr;
    }
    return h;
}

// Window w owns reads win_seq_start[w] .. win_seq_start[w+1]-1. Read r spans bytes
// seq_off[r] .. seq_off[r+1]-1 of seq_bytes and qual_bytes (Phred+33, no terminator).
extern "C" size_t mylo_gpupoa_consensus(void* vh, size_t n_windows, const size_t* win_seq_start, const size_t* seq_off,
                                        const uint8_t* seq_bytes, const uint8_t* qual_bytes, mylo_gpupoa_cb cb,
                                        void* ctx) {
    Handle* h = static_cast<Handle*>(vh);
    std::lock_guard<std::mutex> lock(h->call_mutex);
    std::atomic<size_t> next{0}, ok{0};
    const size_t CHUNK = 64;
    std::vector<std::thread> threads;
    for (auto& worker : h->workers) {
        threads.emplace_back([&, wp = &worker]() {
            cudaSetDevice(0);
            Batch* batch = wp->batch.get();
            std::vector<size_t> in_batch;
            std::vector<std::vector<int8_t>> weights;
            auto flush = [&]() {
                if (in_batch.empty()) return;
                batch->generate_poa();
                std::vector<std::string> cons;
                std::vector<std::vector<uint16_t>> cov;
                std::vector<StatusType> st;
                batch->get_consensus(cons, cov, st);
                for (size_t g = 0; g < in_batch.size() && g < cons.size(); g++) {
                    if (in_batch[g] == SIZE_MAX) continue;
                    if (g < st.size() && st[g] == StatusType::success && !cons[g].empty()) {
                        cb(ctx, in_batch[g], cons[g].data(), cons[g].size());
                        ok++;
                    }
                }
                in_batch.clear();
                batch->reset();
            };
            while (true) {
                size_t start = next.fetch_add(CHUNK);
                if (start >= n_windows) break;
                size_t end = std::min(n_windows, start + CHUNK);
                for (size_t w = start; w < end; w++) {
                    Group g;
                    weights.clear();
                    for (size_t r = win_seq_start[w]; r < win_seq_start[w + 1]; r++) {
                        size_t len = seq_off[r + 1] - seq_off[r];
                        std::vector<int8_t> wt(len);
                        for (size_t i = 0; i < len; i++)
                            wt[i] = int8_t(std::max(1, std::min(int(qual_bytes[seq_off[r] + i]) - 33, 100)));
                        weights.push_back(std::move(wt));
                    }
                    size_t k = 0;
                    for (size_t r = win_seq_start[w]; r < win_seq_start[w + 1]; r++, k++)
                        g.push_back({reinterpret_cast<const char*>(seq_bytes + seq_off[r]), weights[k].data(),
                                     int32_t(seq_off[r + 1] - seq_off[r])});
                    std::vector<StatusType> seq_status;
                    StatusType st = batch->add_poa_group(seq_status, g);
                    if (st == StatusType::exceeded_maximum_poas) {
                        flush();
                        seq_status.clear();
                        st = batch->add_poa_group(seq_status, g);
                    }
                    bool all_seqs_ok = std::all_of(seq_status.begin(), seq_status.end(),
                                                   [](StatusType s) { return s == StatusType::success; });
                    if (st == StatusType::success && all_seqs_ok) in_batch.push_back(w);
                    else if (st == StatusType::success) {
                        // Group was added without some reads; its consensus would differ from
                        // the CPU's input set. Keep it in the batch but don't report it.
                        in_batch.push_back(SIZE_MAX);
                    }
                }
            }
            flush();
        });
    }
    for (auto& t : threads) t.join();
    return ok.load();
}

extern "C" void mylo_gpupoa_destroy(void* vh) {
    Handle* h = static_cast<Handle*>(vh);
    for (auto& w : h->workers) {
        w.batch.reset();
        if (w.stream) cudaStreamDestroy(w.stream);
    }
    delete h;
}
