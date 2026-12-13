// Traces the overhand shuffle on a small deck with FIXED packet sizes,
// so the output can be checked by hand against what the physical shuffle does.
//
// Physical overhand: hold the deck in one hand, peel a small packet off
// the TOP with your thumb into the other hand, then peel the next packet
// ON TOP of that one, and so on. Packet order reverses; the cards inside
// each packet keep their order.
//
//   [1 2 3 4 5 6], packets of 2  ->  peel {1,2}       : [1 2]
//                                    peel {3,4} on top: [3 4 1 2]
//                                    peel {5,6} on top: [5 6 3 4 1 2]
//   expected result: 5 6 3 4 1 2
//
// The last case is the important one: two passes with identical packet
// boundaries must return the deck to its starting order, because reversing
// the packet order twice restores it. That round trip is the mechanism
// behind the odd/even parity visible in the overhand results.
//
// Build:  g++ -O2 -std=c++17 -o verify_overhand verify_overhand.cpp

#include <iostream>
#include <deque>
#include <string>
#include <vector>

// The exact packet loop from overhand_shuffle in src/main.cpp, with the
// random packet size replaced by a supplied list.
std::deque<int> overhand_once(const std::deque<int>& in,
                               const std::vector<int>& packet_sizes){
    std::deque<int> result;
    int pos = 0;
    int size = static_cast<int>(in.size());
    size_t which = 0;
    while(pos < size){
        int packet_size = std::min(packet_sizes[which++], size - pos);
        for(int i = 0; i < packet_size; i++){
            result.push_front(in[pos + packet_size - 1 - i]);
        }
        pos += packet_size;
    }
    return result;
}

void show(const std::string& label, const std::deque<int>& d){
    std::cout << label;
    for(int v : d) std::cout << v << " ";
    std::cout << "\n";
}

int main(){
    std::deque<int> deck = {1,2,3,4,5,6};

    show("start                        : ", deck);

    auto r1 = overhand_once(deck, {2,2,2});
    show("packets {1,2}{3,4}{5,6}      : ", r1);
    std::cout << "expected                     : 5 6 3 4 1 2\n\n";

    auto r2 = overhand_once(deck, {1,1,1,1,1,1});
    show("packets all size 1           : ", r2);
    std::cout << "expected (full reversal)     : 6 5 4 3 2 1\n\n";

    auto r3 = overhand_once(deck, {6});
    show("packet {1..6} (one packet)   : ", r3);
    std::cout << "expected (unchanged)         : 1 2 3 4 5 6\n\n";

    auto r4 = overhand_once(deck, {3,1,2});
    show("packets {1,2,3}{4}{5,6}      : ", r4);
    std::cout << "expected                     : 5 6 4 1 2 3\n\n";

    auto twice = overhand_once(overhand_once(deck, {2,2,2}), {2,2,2});
    show("two passes, same boundaries  : ", twice);
    std::cout << "expected (back to start)     : 1 2 3 4 5 6\n";
}
