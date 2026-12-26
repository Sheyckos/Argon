#include "discord.h"

#include <windows.h>

#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <mutex>
#include <thread>

namespace {

const char* const kClientId = "1568305435537186867";
enum Op : uint32_t { OpHandshake = 0, OpFrame = 1, OpClose = 2, OpPing = 3, OpPong = 4 };

struct Pipe {
    HANDLE handle = INVALID_HANDLE_VALUE;
    ~Pipe() { close(); }
    void close() {
        if (handle != INVALID_HANDLE_VALUE) CloseHandle(handle);
        handle = INVALID_HANDLE_VALUE;
    }
    bool open() {
        for (int i = 0; i < 10; ++i) {
            char name[64];
            std::snprintf(name, sizeof name, "\\\\.\\pipe\\discord-ipc-%d", i);
            handle = CreateFileA(name, GENERIC_READ | GENERIC_WRITE, 0, nullptr, OPEN_EXISTING, 0, nullptr);
            if (handle != INVALID_HANDLE_VALUE) return true;
        }
        return false;
    }
    bool write(uint32_t op, const std::string& json) {
        std::string frame(8 + json.size(), '\0');
        const uint32_t size = (uint32_t)json.size();
        memcpy(&frame[0], &op, 4);
        memcpy(&frame[4], &size, 4);
        memcpy(&frame[8], json.data(), json.size());
        DWORD written = 0;
        return WriteFile(handle, frame.data(), (DWORD)frame.size(), &written, nullptr) && written == frame.size();
    }
    // 1: read a frame. 0: nothing yet. -1: the pipe is gone. It only reads what has arrived, so it can't block.
    int read(uint32_t& op, std::string& json) {
        DWORD available = 0;
        if (!PeekNamedPipe(handle, nullptr, 0, nullptr, &available, nullptr)) return -1;
        if (available < 8) return 0;
        uint32_t header[2];
        DWORD got = 0;
        if (!PeekNamedPipe(handle, header, 8, &got, nullptr, nullptr) || got != 8) return -1;
        if (header[1] > (1u << 20)) return -1;
        if (available < 8 + header[1]) return 0;
        std::string frame(8 + header[1], '\0');
        if (!ReadFile(handle, &frame[0], (DWORD)frame.size(), &got, nullptr) || got != frame.size()) return -1;
        op = header[0];
        json = frame.substr(8);
        return 1;
    }
    // Waits for the next frame that isn't a ping.
    int wait(uint32_t& op, std::string& json, int milliseconds) {
        for (int waited = 0; waited < milliseconds; waited += 20) {
            const int r = read(op, json);
            if (r < 0) return r;
            if (r > 0 && op == OpPing) { if (!write(OpPong, json)) return -1; continue; }
            if (r > 0) return r;
            Sleep(20);
        }
        return 0;
    }
};

std::string jsonText(const std::string& text) {
    std::string out = "\"";
    for (const char c : text) {
        if (c == '"' || c == '\\') { out += '\\'; out += c; }
        else if ((unsigned char)c < 0x20) { char code[8]; std::snprintf(code, sizeof code, "\\u%04x", c); out += code; }
        else out += c;
    }
    return out + "\"";
}

// Discord refuses a whole status when a line is too long, so a long name is cut, between UTF-8 characters.
std::string cutToLimit(std::string text) {
    const size_t limit = 120;
    if (text.size() <= limit) return text;
    size_t end = limit;
    while (end > 0 && ((unsigned char)text[end] & 0xC0) == 0x80) --end;
    return text.substr(0, end);
}

std::string handshakeJson() { return std::string("{\"v\":1,\"client_id\":\"") + kClientId + "\"}"; }

std::string activityJson(const std::string& details, long long startSeconds, int nonce) {
    std::string activity = "{\"timestamps\":{\"start\":" + std::to_string(startSeconds) + "}";
    if (!details.empty()) activity += ",\"details\":" + jsonText(cutToLimit(details));
    activity += "}";
    return "{\"cmd\":\"SET_ACTIVITY\",\"args\":{\"pid\":" + std::to_string(GetCurrentProcessId()) +
           ",\"activity\":" + activity + "},\"nonce\":\"" + std::to_string(nonce) + "\"}";
}

bool handshake(Pipe& pipe, std::string& reply) {
    uint32_t op = 0;
    if (!pipe.write(OpHandshake, handshakeJson())) return false;
    return pipe.wait(op, reply, 3000) > 0 && op == OpFrame;
}

struct Shared {
    std::mutex mutex;
    std::condition_variable changed;
    std::string details, status = "waiting for Discord";
    int version = 0;
};
Shared* g_shared = nullptr; // never freed: the thread outlives everything, and it must not touch anything destroyed at exit

void setStatus(Shared& s, const std::string& status) {
    std::lock_guard<std::mutex> lock(s.mutex);
    s.status = status;
}

void connectionThread(Shared* s) {
    const long long start = (long long)std::time(nullptr);
    int nonce = 0;
    for (;;) {
        Pipe pipe;
        std::string reply;
        if (pipe.open() && handshake(pipe, reply)) {
            setStatus(*s, "connected");
            int sent = -1;
            for (;;) {
                std::string details;
                int version;
                {
                    std::unique_lock<std::mutex> lock(s->mutex);
                    s->changed.wait_for(lock, std::chrono::seconds(1), [&] { return s->version != sent; });
                    details = s->details;
                    version = s->version;
                }
                if (version != sent) {
                    if (!pipe.write(OpFrame, activityJson(details, start, ++nonce))) break;
                    sent = version;
                }
                uint32_t op = 0;
                int r;
                while ((r = pipe.read(op, reply)) > 0) {
                    if (op == OpPing && !pipe.write(OpPong, reply)) r = -1;
                    if (op == OpClose) r = -1;
                    if (op == OpFrame && reply.find("\"ERROR\"") != std::string::npos) setStatus(*s, "refused: " + reply);
                    if (r < 0) break;
                }
                if (r < 0) break;
            }
        }
        pipe.close();
        setStatus(*s, "waiting for Discord");
        Sleep(15000); // Discord may start at any time
    }
}

} // namespace

void discordStart() {
    if (g_shared) return;
    g_shared = new Shared;
    std::thread(connectionThread, g_shared).detach();
}

void discordSetDetails(const std::string& details) {
    if (!g_shared) return;
    {
        std::lock_guard<std::mutex> lock(g_shared->mutex);
        if (g_shared->details == details && g_shared->version > 0) return;
        g_shared->details = details;
        ++g_shared->version;
    }
    g_shared->changed.notify_all();
}

std::string discordStatus() {
    if (!g_shared) return {};
    std::lock_guard<std::mutex> lock(g_shared->mutex);
    return g_shared->status;
}

int discordCheck(const std::string& details, std::string& reply) {
    Pipe pipe;
    if (!pipe.open()) { reply = "Discord isn't running"; return 2; }
    if (!handshake(pipe, reply)) return 1;
    uint32_t op = 0;
    if (!pipe.write(OpFrame, activityJson(details, (long long)std::time(nullptr), 1))) { reply = "write failed"; return 1; }
    if (pipe.wait(op, reply, 3000) <= 0) { reply = "no reply"; return 1; }
    return op == OpFrame && reply.find("\"ERROR\"") == std::string::npos ? 0 : 1;
}
