CXX      ?= g++
CXXFLAGS ?= -O3 -std=c++17 -Wall
LDFLAGS  ?= -pthread

BIN_DIR  := bin

.PHONY: all run validate clean

all: $(BIN_DIR)/shuffle

# Main experiment: four shuffle algorithms x shuffle counts 1..15,
# writing one CSV per algorithm into the current directory.
$(BIN_DIR)/shuffle: src/main.cpp src/validation.h | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) -o $@ src/main.cpp

# Hand-checkable trace of the overhand shuffle on a 6-card deck.
$(BIN_DIR)/verify_overhand: validation/verify_overhand.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -o $@ validation/verify_overhand.cpp

$(BIN_DIR):
	mkdir -p $(BIN_DIR)

run: $(BIN_DIR)/shuffle
	./$(BIN_DIR)/shuffle

# Reference checks: the overhand unit test plus the Python scripts that
# reproduce the published Bayer-Diaconis values independently.
validate: $(BIN_DIR)/verify_overhand
	./$(BIN_DIR)/verify_overhand
	python3 validation/verify_eulerian_table.py
	python3 validation/verify_rising_sequences.py
	python3 validation/verify_distributional_tvd.py

clean:
	rm -rf $(BIN_DIR)
