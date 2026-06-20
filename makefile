
all:
	g++ -O3 -std=c++17 -o BM Sandwich.cpp sfmt/SFMT.c

clean:
	rm BM