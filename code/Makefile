all: run rundebug test

run: *.cpp *.h
		g++ run.cpp -Wall -g -std=c++11 -O3 ../dSFMT/dSFMT.c -o run

rundebug: *.cpp *.h
		g++ run.cpp -Wall -g -DDEBUG -std=c++11 -O3 ../dSFMT/dSFMT.c -o rundebug 

Gene_userInfo: *.cpp *.h
		g++ Gene_userInfo.cpp -Wall -std=c++11 -O3 ../dSFMT/dSFMT.c -o Gene_userInfo