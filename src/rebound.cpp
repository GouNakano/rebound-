/**
 * @file    rebound.cpp
 * @brief   Various REBOUND control structures and routines (Windows-only).
 * @author  Hanno Rein <hanno@hanno-rein.de>
 */
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <io.h>
#include <intrin.h>
#include <immintrin.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cctype>
#include <cstdint>
#include <csignal>
#include <vector>
#include <print>

#include "rebound.h"
#include "simulation.h"
#include "integrator.h"

#define isatty _isatty
#define STDERR_FILENO 2

#define STRINGIFY(s) str(s)
#define str(s) #s

const uint32_t reb_string_size_max = REB_STRING_SIZE_MAX;
const size_t reb_messages_max_N = 10;
const char* reb_version_str = "5.2.1";
const char* reb_githash_str = STRINGIFY(GITHASH);

volatile sig_atomic_t reb_sigint;

void Trebound::reb_exit(const char* const msg)
{
    std::vector<std::vector<char>> empty_messages;
    reb_message(empty_messages, 0, REB_MESSAGE_TYPE_ERROR, msg);
    exit(EXIT_FAILURE);
}

void Trebound::reb_message(std::vector<std::vector<char>>& messages, int save_messages, REB_MESSAGE_TYPE type, const char* const msg)
{
    if (save_messages == 0 || messages.empty() == true)
    {
        std::println(stderr, "");
        switch (type)
        {
            case REB_MESSAGE_TYPE_INFO:
            {
                std::print(stderr, REB_STR_BOLD "REBOUND Message!" REB_STR_RESET);
                break;
            }
            case REB_MESSAGE_TYPE_WARNING:
            {
                if (isatty(STDERR_FILENO))
                {
                    std::print(stderr, REB_STR_YELLOW_BOLD "Warning!" REB_STR_RESET);
                }
                else
                {
                    std::print(stderr, "Warning!");
                }
                break;
            }
            case REB_MESSAGE_TYPE_ERROR:
            {
                if (isatty(STDERR_FILENO))
                {
                    std::print(stderr, REB_STR_RED_BOLD "Error!" REB_STR_RESET);
                }
                else
                {
                    std::print(stderr, "Error!");
                }
                break;
            }
        }
        std::println(stderr, "{}",msg);
    }
    else
    {
        size_t n = 0;
        for (; n < reb_messages_max_N; n++)
        {
            if (messages[n].empty())
            {
                break;
            }
        }
        if (n == reb_messages_max_N)
        {
            messages.erase(messages.begin());
            messages.resize(reb_messages_max_N);
        }
        messages[n].resize(reb_string_size_max,0);
        messages[n][0] = (char)type;

        std::copy_n(std::string_view(msg).begin(), reb_string_size_max - 2, messages[n].begin() + 1);
    }
}


//
void Trebound::reb_sigint_handler(int signum)
{
    if (signum == SIGINT)
    {
        reb_sigint += 1;
    }
}
