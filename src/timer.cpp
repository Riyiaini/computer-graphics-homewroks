#include "timer.h"

namespace CGL{

TEMPLATENAME
CLASSTYPE::MyTimer() : timer_mode_(TimerMode::OFF) {
    if (std::is_same<T, std::chrono::seconds>::value) {
        unit_ = "s ";
    } else if (std::is_same<T, std::chrono::milliseconds>::value) {
        unit_ = "ms ";
    } else if (std::is_same<T, std::chrono::microseconds>::value) {
        unit_ = "μs ";
    } else if (std::is_same<T, std::chrono::nanoseconds>::value) {
        unit_ = "ns ";
    } else {
        throw std::invalid_argument("time unit dosen't match");
    }
};

TEMPLATENAME
void CLASSTYPE::start() {
    timer_mode_ = TimerMode::ON;
    start_ = std::chrono::high_resolution_clock::now();
}

TEMPLATENAME
void CLASSTYPE::print_duration(const char *description, bool newline) {

    auto end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<T>(end - start_).count(); 

    if (timer_mode_ == TimerMode::OFF)
        return;

    total_count_++;
    total_time_ += static_cast<int>(duration);  
    int print_time;

    switch (timer_mode_) {
        case TimerMode::ON:
            print_time = static_cast<int>(duration);
            break;
        case TimerMode::AVG:
            print_time = total_time_ / total_count_;
    }
   
    const char *line_start = newline ? "\n" : "\r\033[K";

    printf("%s %s: %d %s", line_start, description, print_time, unit_.c_str());
    fflush(stdout);

    start_ = std::chrono::high_resolution_clock::now();
}

TEMPLATENAME
void CLASSTYPE::reset() {
    total_count_ = 0;
    total_time_ = 0;
    timer_mode_ = TimerMode::OFF;
}

TEMPLATENAME
void CLASSTYPE::start_average() {
    start_ = std::chrono::high_resolution_clock::now();
    timer_mode_ = TimerMode::AVG;
}

TEMPLATENAME
int CLASSTYPE::total_count_ = 0;
TEMPLATENAME
int CLASSTYPE::total_time_ = 0;

template class MyTimer<std::chrono::seconds>;
template class MyTimer<std::chrono::milliseconds>;
template class MyTimer<std::chrono::microseconds>;
template class MyTimer<std::chrono::nanoseconds>;

};