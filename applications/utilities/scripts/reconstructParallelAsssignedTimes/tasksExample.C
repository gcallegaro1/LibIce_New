#include <iostream>
#include <thread>
#include <vector>
#include <mutex>

using namespace std;

const int numProcessors = 2; // Number of processors

mutex mtx; // Mutex for synchronizing access to shared data

// Function representing a task
void doTask(int time, int processorId) {
    // Simulate task execution
    this_thread::sleep_for(chrono::seconds(time)); // Simulate execution time
    
    // Print completion message
    lock_guard<mutex> lock(mtx);
    cout << "Task with time " << time << " completed by processor " << processorId << endl;
}

// Function for processor thread
void processorThread(int processorId, const vector<int>& times) {
    for (size_t i = 0; i < times.size(); ++i) {
        int time = times[i];
        doTask(time, processorId);
    }
}

int main() {
    vector<int> times = {0, 1, 2, 5, 7, 12}; // List of times
    
    vector<thread> processors;
    
    // Start processor threads
    for (int i = 0; i < numProcessors; ++i) {
        processors.emplace_back(processorThread, i, ref(times));
    }
    
    // Join processor threads with main thread
    for (std::thread& processor : processors) {
        processor.join();
    }
    
    return 0;
}
