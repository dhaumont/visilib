/*
Visilib, an open source library for exact visibility computation.
Copyright(C) 2021 by Denis Haumont

This file is part of Visilib.

Visilib is free software : you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

Visilib is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with Visilib. If not, see <http://www.gnu.org/licenses/>
*/

/* The pictures the demo exports (see DemoImageFile): written, then read back chunk by chunk. The signature, the
header, every CRC, the stored blocks of the zlib stream and its Adler-32 are checked, and the rows read back must be
the pixels written. The known CRC and Adler of "123456789" and "Wikipedia" pin the two checksums themselves. */

#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <string>
#include <vector>

#include "../demo/demo_image_file.h"
#include "test_definition.h"

using namespace visilibDemo;

namespace
{
    uint32_t readU32(const std::vector<unsigned char>& aBytes, size_t anOffset)
    {
        return (uint32_t(aBytes[anOffset]) << 24) | (uint32_t(aBytes[anOffset + 1]) << 16) | (uint32_t(aBytes[anOffset + 2]) << 8) | aBytes[anOffset + 3];
    }

    /* Reads a PNG written by DemoImageFile back into its pixels: false, with the reason, on any defect. */
    bool readPng(const std::string& aPath, int& aWidth, int& aHeight, int& aChannels, std::vector<unsigned char>& aPixels, std::string& aReason)
    {
        std::ifstream stream(aPath, std::ios::binary);
        const std::vector<unsigned char> file((std::istreambuf_iterator<char>(stream)), std::istreambuf_iterator<char>());
        const unsigned char signature[8] = { 0x89, 'P', 'N', 'G', '\r', '\n', 0x1A, '\n' };
        if (file.size() < 8 || std::memcmp(file.data(), signature, 8) != 0)
        {
            aReason = "no PNG signature";
            return false;
        }
        std::vector<unsigned char> zlib;
        bool header = false, end = false;
        size_t offset = 8;
        while (offset + 12 <= file.size() && !end)
        {
            const uint32_t length = readU32(file, offset);
            if (offset + 12 + length > file.size())
            {
                aReason = "a chunk runs past the end of the file";
                return false;
            }
            const std::string type(file.begin() + offset + 4, file.begin() + offset + 8);
            if (DemoImageFile::computeCrc(file.data() + offset + 4, length + 4) != readU32(file, offset + 8 + length))
            {
                aReason = "bad CRC in " + type;
                return false;
            }
            const unsigned char* data = file.data() + offset + 8;
            if (type == "IHDR")
            {
                aWidth = int(readU32(file, offset + 8));
                aHeight = int(readU32(file, offset + 12));
                aChannels = data[9] == 6 ? 4 : data[9] == 2 ? 3 : 0;
                header = length == 13 && data[8] == 8 && aChannels != 0 && data[10] == 0 && data[11] == 0 && data[12] == 0;
            }
            else if (type == "IDAT")
                zlib.insert(zlib.end(), data, data + length);
            else if (type == "IEND")
                end = true;
            offset += 12 + length;
        }
        if (!header || !end || offset != file.size())
        {
            aReason = "bad IHDR, no IEND, or bytes after it";
            return false;
        }
        // the zlib stream: header, stored blocks, Adler-32
        if (zlib.size() < 6 || zlib[0] != 0x78 || (zlib[0] * 256 + zlib[1]) % 31 != 0)
        {
            aReason = "bad zlib header";
            return false;
        }
        std::vector<unsigned char> raw;
        size_t z = 2;
        bool last = false;
        while (!last)
        {
            if (z + 5 > zlib.size() || (zlib[z] & 6) != 0)
            {
                aReason = "not a stored block";
                return false;
            }
            last = (zlib[z] & 1) != 0;
            const unsigned length = zlib[z + 1] | (zlib[z + 2] << 8);
            const unsigned complement = zlib[z + 3] | (zlib[z + 4] << 8);
            if ((length ^ 0xFFFF) != complement || z + 5 + length > zlib.size())
            {
                aReason = "bad stored block length";
                return false;
            }
            raw.insert(raw.end(), zlib.begin() + z + 5, zlib.begin() + z + 5 + length);
            z += 5 + length;
        }
        if (z + 4 != zlib.size() || readU32(zlib, z) != DemoImageFile::computeAdler(raw.data(), raw.size()))
        {
            aReason = "bad Adler-32";
            return false;
        }
        const size_t rowSize = size_t(aWidth) * size_t(aChannels);
        if (raw.size() != (rowSize + 1) * size_t(aHeight))
        {
            aReason = "not the size of the image";
            return false;
        }
        aPixels.clear();
        for (int y = 0; y < aHeight; y++)
        {
            if (raw[y * (rowSize + 1)] != 0)
            {
                aReason = "a row has a filter";
                return false;
            }
            aPixels.insert(aPixels.end(), raw.begin() + y * (rowSize + 1) + 1, raw.begin() + (y + 1) * (rowSize + 1));
        }
        return true;
    }

    bool roundTrip(const std::string& aFolder, int aWidth, int aHeight, int aChannels, std::string& aReason)
    {
        std::vector<unsigned char> pixels(size_t(aWidth) * aHeight * aChannels);
        for (size_t i = 0; i < pixels.size(); i++)
            pixels[i] = (unsigned char)((i * 2654435761u) >> 13);
        const std::string path = aFolder + "/image_" + std::to_string(aWidth) + "x" + std::to_string(aHeight) + "x" + std::to_string(aChannels) + ".png";
        if (!DemoImageFile::writePng(path, aWidth, aHeight, aChannels, pixels))
        {
            aReason = path + ": not written";
            return false;
        }
        int width = 0, height = 0, channels = 0;
        std::vector<unsigned char> read;
        if (!readPng(path, width, height, channels, read, aReason))
        {
            aReason = path + ": " + aReason;
            return false;
        }
        if (width != aWidth || height != aHeight || channels != aChannels || read != pixels)
        {
            aReason = path + ": not the pixels written";
            return false;
        }
        std::cout << "  " << path << ": " << std::filesystem::file_size(path) << " bytes, read back" << std::endl;
        return true;
    }
}

bool ImageFileTest(std::string& aReason)
{
    const unsigned char* check = reinterpret_cast<const unsigned char*>("123456789");
    const unsigned char* wikipedia = reinterpret_cast<const unsigned char*>("Wikipedia");
    if (DemoImageFile::computeCrc(check, 9) != 0xCBF43926u || DemoImageFile::computeAdler(wikipedia, 9) != 0x11E60398u)
    {
        aReason = "the CRC-32 or the Adler-32 is not the standard one";
        return false;
    }
    const std::string folder = (std::filesystem::temp_directory_path() / "visilib_image_file_test").string();
    std::filesystem::create_directories(folder);
    // a single pixel; a small RGBA image; rows of 70000 bytes, so that the stream spans several stored blocks
    return roundTrip(folder, 1, 1, 3, aReason) && roundTrip(folder, 7, 5, 4, aReason) && roundTrip(folder, 23334, 3, 3, aReason);
}
