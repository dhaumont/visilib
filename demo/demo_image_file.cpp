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

#include "demo_image_file.h"
#include "demo_helper.h"

#include <algorithm>
#include <array>
#include <ctime>
#include <filesystem>
#include <fstream>

using namespace visilibDemo;

namespace
{
    void appendU32(std::vector<unsigned char>& aBytes, uint32_t aValue)
    {
        aBytes.push_back((unsigned char)(aValue >> 24));
        aBytes.push_back((unsigned char)(aValue >> 16));
        aBytes.push_back((unsigned char)(aValue >> 8));
        aBytes.push_back((unsigned char)aValue);
    }

    /* A chunk: its length, its type, its data, and the CRC of the type and the data. */
    void appendChunk(std::vector<unsigned char>& aFile, const char* aType, const std::vector<unsigned char>& aData)
    {
        appendU32(aFile, uint32_t(aData.size()));
        const size_t start = aFile.size();
        aFile.insert(aFile.end(), aType, aType + 4);
        aFile.insert(aFile.end(), aData.begin(), aData.end());
        appendU32(aFile, DemoImageFile::computeCrc(aFile.data() + start, aFile.size() - start));
    }
}

uint32_t DemoImageFile::computeCrc(const unsigned char* aData, size_t aSize, uint32_t aCrc)
{
    static const std::array<uint32_t, 256> table = []()
    {
        std::array<uint32_t, 256> t{};
        for (uint32_t n = 0; n < 256; n++)
        {
            uint32_t c = n;
            for (int k = 0; k < 8; k++)
                c = (c & 1) ? 0xEDB88320u ^ (c >> 1) : c >> 1;
            t[n] = c;
        }
        return t;
    }();
    uint32_t c = aCrc ^ 0xFFFFFFFFu;
    for (size_t i = 0; i < aSize; i++)
        c = table[(c ^ aData[i]) & 0xFF] ^ (c >> 8);
    return c ^ 0xFFFFFFFFu;
}

uint32_t DemoImageFile::computeAdler(const unsigned char* aData, size_t aSize, uint32_t anAdler)
{
    uint32_t a = anAdler & 0xFFFF, b = anAdler >> 16;
    for (size_t i = 0; i < aSize; i++)
    {
        a = (a + aData[i]) % 65521;
        b = (b + a) % 65521;
    }
    return (b << 16) | a;
}

bool DemoImageFile::writePng(const std::string& aPath, int aWidth, int aHeight, int aChannels, const std::vector<unsigned char>& aPixels)
{
    if (aWidth <= 0 || aHeight <= 0 || (aChannels != 3 && aChannels != 4))
        return false;
    const size_t rowSize = size_t(aWidth) * size_t(aChannels);
    if (aPixels.size() < rowSize * size_t(aHeight))
        return false;

    // the raw data: each row behind its filter byte (0: none)
    std::vector<unsigned char> raw;
    raw.reserve((rowSize + 1) * size_t(aHeight));
    for (int y = 0; y < aHeight; y++)
    {
        raw.push_back(0);
        raw.insert(raw.end(), aPixels.begin() + y * rowSize, aPixels.begin() + (y + 1) * rowSize);
    }

    // the zlib stream: its header (deflate, 32K window, no dictionary), stored blocks of at most 65535 bytes, Adler-32
    std::vector<unsigned char> zlib = { 0x78, 0x01 };
    size_t offset = 0;
    do
    {
        const size_t length = std::min<size_t>(65535, raw.size() - offset);
        const bool last = offset + length == raw.size();
        zlib.push_back(last ? 1 : 0);
        zlib.push_back((unsigned char)(length & 0xFF));
        zlib.push_back((unsigned char)(length >> 8));
        zlib.push_back((unsigned char)(~length & 0xFF));
        zlib.push_back((unsigned char)((~length >> 8) & 0xFF));
        zlib.insert(zlib.end(), raw.begin() + offset, raw.begin() + offset + length);
        offset += length;
    } while (offset < raw.size());
    appendU32(zlib, computeAdler(raw.data(), raw.size()));

    std::vector<unsigned char> header;
    appendU32(header, uint32_t(aWidth));
    appendU32(header, uint32_t(aHeight));
    header.push_back(8);                          // bits per channel
    header.push_back(aChannels == 4 ? 6 : 2);     // colour type: RGBA or RGB
    header.push_back(0);                          // compression: deflate
    header.push_back(0);                          // filter method
    header.push_back(0);                          // no interlace

    std::vector<unsigned char> file = { 0x89, 'P', 'N', 'G', '\r', '\n', 0x1A, '\n' };
    appendChunk(file, "IHDR", header);
    appendChunk(file, "IDAT", zlib);
    appendChunk(file, "IEND", {});

    std::ofstream stream(aPath, std::ios::binary);
    if (!stream)
        return false;
    stream.write(reinterpret_cast<const char*>(file.data()), std::streamsize(file.size()));
    return bool(stream);
}

std::string DemoImageFile::picturesFolder()
{
    return (std::filesystem::path(DemoHelper::dataFolder()).parent_path() / "pictures").string();
}

std::string DemoImageFile::getTimestamp()
{
    const std::time_t now = std::time(nullptr);
    std::tm local{};
#ifdef _WIN32
    localtime_s(&local, &now);
#else
    localtime_r(&now, &local);
#endif
    char buffer[32];
    std::strftime(buffer, sizeof(buffer), "%Y-%m-%d_%H-%M-%S", &local);
    return buffer;
}

std::string DemoImageFile::getPicturePath(const std::string& aStamp, const std::string& aSuffix)
{
    const std::string folder = picturesFolder();
    std::error_code error;
    std::filesystem::create_directories(folder, error);
    return folder + "/" + aStamp + "_" + aSuffix + ".png";
}
