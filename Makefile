CC=/usr/bin/g++-11
SRC=./src
INCL=./incl
BIN=./bin

# btllib install folder (has include/ and lib/); change if btllib is elsewhere
BTLLIB=./btllib_install
BTLLIB_INC=$(BTLLIB)/include
BTLLIB_LIB=$(abspath $(BTLLIB)/lib)

CXXFLAGS=-std=c++17 -fopenmp -I $(INCL) -I $(BTLLIB_INC)
LDFLAGS=-L $(BTLLIB_LIB) -Wl,-rpath,$(BTLLIB_LIB) -l btllib


build:
	mkdir -p $(BIN)
	$(CC) -O3 $(CXXFLAGS) $(SRC)/*.cpp $(LDFLAGS) -o $(BIN)/konuseg.out

clean:
	rm -rf $(BIN)/konuseg.out

debug:
	mkdir -p $(BIN)
	$(CC) -g $(CXXFLAGS) $(SRC)/*.cpp $(LDFLAGS) -o $(BIN)/konuseg.out

run_test:
	$(BIN)/konuseg.out -fa test/test.fa -fq test/test.fq -o test/test_result.bed -g 100000000 -s 11111111111111111111111111111111 -k 32 -anum 1174 -knum 6000 -fpr 0.01 -w 5 -minseg 64 -c_thresh 0.5