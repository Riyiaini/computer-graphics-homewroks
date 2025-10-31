#include <iostream>
#include <type_traits>
#include <chrono>

namespace CGL{

#define TEMPLATENAME template<typename T>
#define CLASSTYPE MyTimer<T>

enum class TimerMode { OFF = 0, ON, AVG };

template<typename T>
class MyTimer {
private:
    static int total_count_;
    static int total_time_;
    TimerMode timer_mode_;
    std::string unit_;
    std::chrono::_V2::system_clock::time_point start_;

public:
    MyTimer();
    MyTimer(const MyTimer& other) = delete;
    MyTimer& operator=(const MyTimer& other) = delete;

    void start();
    void start_average();
    void print_duration(const char *description, bool newline = true);
    void reset();
};

};