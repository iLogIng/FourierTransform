#include "pnmstream.hpp"

int main()
{
    pnmstream::PNMStream<pnmstream::PPMBuffer> stream;
    pnmstream::PNMDrawer<pnmstream::RGB> drawer(stream.buffer());

    return 0;
}
