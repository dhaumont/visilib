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

#include "demo_bake_file.h"

#include <filesystem>
#include <fstream>
#include <sstream>

#include "helper_binary_stream.h"

using namespace visilib;

namespace visilibDemo
{
    namespace
    {
        const char cMagic[4] = { 'V', 'B', 'A', 'K' };
        const uint32_t cMaximumRecord = 1u << 31;   /* a guard against a damaged length */
    }

    DemoBakedScene::DemoBakedScene(const DemoBakedScene& anOther)
    {
        std::lock_guard<std::mutex> lock(anOther.mMutex);
        mPatches = anOther.mPatches;
        mTrianglePatches = anOther.mTrianglePatches;
        mGroundPatches = anOther.mGroundPatches;
        mFirst = anOther.mFirst;
        mLightCount = anOther.mLightCount;
        mEntries = anOther.mEntries;
        mRevision = anOther.mRevision;
    }

    void DemoBakedScene::setPatches(std::vector<DemoReceiverPatch> somePatches, size_t aTriangleCount, size_t aLightCount)
    {
        const std::vector<size_t> counts(somePatches.size(), aLightCount);
        setPatches(std::move(somePatches), aTriangleCount, counts);
    }

    void DemoBakedScene::setPatches(std::vector<DemoReceiverPatch> somePatches, size_t aTriangleCount, const std::vector<size_t>& someLightCounts)
    {
        std::lock_guard<std::mutex> lock(mMutex);
        mPatches = std::move(somePatches);
        mTrianglePatches.assign(aTriangleCount, -1);
        mGroundPatches.clear();
        for (size_t p = 0; p < mPatches.size(); p++)
        {
            if (mPatches[p].ground)
                mGroundPatches.push_back(p);
            for (size_t t : mPatches[p].triangles)
            {
                if (t < aTriangleCount)
                    mTrianglePatches[t] = int(p);
            }
        }
        mFirst.assign(1, 0);
        mLightCount = 0;
        for (size_t p = 0; p < mPatches.size(); p++)
        {
            mFirst.push_back(mFirst.back() + someLightCounts[p]);
            mLightCount = std::max(mLightCount, someLightCounts[p]);
        }
        mEntries.assign(SIDE_COUNT * mFirst.back(), DemoBakeEntry());
    }

    size_t DemoBakedScene::getIndex(size_t aLight, size_t aPatch, size_t aSide) const
    {
        return aLight < getLightCount(aPatch) && aSide < SIDE_COUNT ? SIDE_COUNT * (mFirst[aPatch] + aLight) + aSide : mEntries.size();
    }

    DemoBakeStatus DemoBakedScene::getStatus(size_t aPatch, size_t aSide) const
    {
        std::lock_guard<std::mutex> lock(mMutex);
        DemoBakeStatus status = DemoBakeStatus::PENDING;
        for (size_t light = 0; light < getLightCount(aPatch); light++)
        {
            const DemoBakeStatus s = mEntries[getIndex(light, aPatch, aSide)].status;
            if (s == DemoBakeStatus::PENDING)
                return s;
            if (light == 0 || s == DemoBakeStatus::TIMED_OUT || s == DemoBakeStatus::FAILED)
                status = s;
        }
        return status;
    }

    DemoBakeEntry DemoBakedScene::getEntry(size_t aLight, size_t aPatch, size_t aSide) const
    {
        std::lock_guard<std::mutex> lock(mMutex);
        const size_t index = getIndex(aLight, aPatch, aSide);
        return index < mEntries.size() ? mEntries[index] : DemoBakeEntry();
    }

    DemoBakeStatus DemoBakedScene::getEntryStatus(size_t aLight, size_t aPatch, size_t aSide) const
    {
        std::lock_guard<std::mutex> lock(mMutex);
        const size_t index = getIndex(aLight, aPatch, aSide);
        return index < mEntries.size() ? mEntries[index].status : DemoBakeStatus::PENDING;
    }

    void DemoBakedScene::setEntry(size_t aLight, size_t aPatch, size_t aSide, const DemoBakeEntry& anEntry)
    {
        std::lock_guard<std::mutex> lock(mMutex);
        const size_t index = getIndex(aLight, aPatch, aSide);
        if (index < mEntries.size())
        {
            mEntries[index] = anEntry;
            mRevision++;
        }
    }

    void DemoBakedScene::getTraces(size_t aLight, std::vector<ShadowDiscontinuityTrace>& someTraces) const
    {
        std::lock_guard<std::mutex> lock(mMutex);
        for (size_t p = 0; p < mPatches.size(); p++)
        {
            for (size_t side = 0; side < SIDE_COUNT && aLight < getLightCount(p); side++)
            {
                const std::vector<ShadowDiscontinuityTrace>& traces = mEntries[getIndex(aLight, p, side)].traces;
                someTraces.insert(someTraces.end(), traces.begin(), traces.end());
            }
        }
    }

    size_t DemoBakedScene::getRevision() const
    {
        std::lock_guard<std::mutex> lock(mMutex);
        return mRevision;
    }

    std::vector<MathVector3d> DemoBakedScene::getGroundPolygon(size_t aLight) const
    {
        if (mGroundPatches.empty())
            return std::vector<MathVector3d>();
        if (mGroundPatches.size() > 1)
        {
            // the tiles: their hull, the ground they were cut from
            std::vector<MathVector3d> points;
            for (size_t p : mGroundPatches)
                points.insert(points.end(), mPatches[p].polygon.begin(), mPatches[p].polygon.end());
            return DemoReceiverGrouping::getPlanarHull(points, mPatches[mGroundPatches[0]].normal);
        }
        const size_t ground = mGroundPatches[0];
        const DemoBakeEntry entry = getEntry(aLight, ground, FRONT);
        if (entry.status == DemoBakeStatus::TREE && entry.tree != nullptr && entry.tree->getLight().getReceiver().size() >= 3)
            return entry.tree->getLight().getReceiver();
        return mPatches[ground].polygon;
    }

    DemoBakedScene::Counts DemoBakedScene::getCounts(size_t aLight, bool aFrontOnly) const
    {
        std::lock_guard<std::mutex> lock(mMutex);
        Counts counts;
        size_t patch = 0;
        for (size_t i = 0; i < mEntries.size(); i++)
        {
            // the entries of a light of a patch are its sides in turn, FRONT first
            while (i / SIDE_COUNT >= mFirst[patch + 1])
                patch++;
            if ((aFrontOnly && i % SIDE_COUNT != FRONT) || (aLight != cAllLights && i / SIDE_COUNT != mFirst[patch] + aLight))
                continue;
            const DemoBakeEntry& entry = mEntries[i];
            counts.total++;
            switch (entry.status)
            {
            case DemoBakeStatus::TREE: counts.trees++; break;
            case DemoBakeStatus::UNLIT: counts.unlit++; break;
            case DemoBakeStatus::TIMED_OUT: counts.timedOut++; break;
            case DemoBakeStatus::FAILED: counts.failed++; break;
            default: break;
            }
            counts.seconds += entry.seconds;
            counts.arcs += entry.traces.size();
        }
        return counts;
    }

    uint64_t DemoBakeFile::hash(const std::string& someBytes)
    {
        Hasher hasher;
        hasher.write(someBytes.data(), someBytes.size());
        return hasher.getHash();
    }

    namespace
    {
        /* The bytes on their way to a stream, given to it by large blocks: a write to the stream for each value of a patch
        table of millions of patches takes longer than the disk. */
        class BlockWriter
        {
        public:
            explicit BlockWriter(std::ostream& aStream) : mStream(aStream) { mBytes.reserve(cBlock); }

            ~BlockWriter() { flush(); }

            void write(const char* someBytes, size_t aCount)
            {
                if (mBytes.size() + aCount > cBlock)
                    flush();
                mBytes.insert(mBytes.end(), someBytes, someBytes + aCount);
            }

        private:
            static constexpr size_t cBlock = size_t(1) << 20;

            void flush()
            {
                mStream.write(mBytes.data(), std::streamsize(mBytes.size()));
                mBytes.clear();
            }

            std::ostream& mStream;
            std::vector<char> mBytes;
        };
    }

    void DemoBakeFile::writeHeader(std::ostream& anOutput, uint64_t aHash, const DemoBakedScene& aScene)
    {
        BlockWriter writer(anOutput);   // gives the last block to the output at the end of the function
        writer.write(cMagic, 4);
        HelperBinaryStream::write(writer, cVersion);
        HelperBinaryStream::write(writer, aHash);
        HelperBinaryStream::write(writer, uint32_t(aScene.getLightCount()));
        HelperBinaryStream::write(writer, uint32_t(aScene.getTrianglePatches().size()));
        HelperBinaryStream::write(writer, uint32_t(aScene.getPatches().size()));
        for (const DemoReceiverPatch& patch : aScene.getPatches())
        {
            HelperBinaryStream::write(writer, uint8_t(patch.kind));
            HelperBinaryStream::write(writer, uint8_t((patch.ground ? 1 : 0) | (patch.oneSided ? 2 : 0)));
            HelperBinaryStream::write(writer, patch.polygon);
            HelperBinaryStream::write(writer, patch.normal);
            HelperBinaryStream::write(writer, uint32_t(patch.triangles.size()));
            for (size_t t : patch.triangles)
                HelperBinaryStream::write(writer, uint32_t(t));
        }
    }

    bool DemoBakeFile::readHeader(std::istream& aStream, uint64_t& aHash, std::vector<DemoReceiverPatch>& somePatches, size_t& aTriangleCount, size_t& aLightCount)
    {
        char magic[4] = { 0, 0, 0, 0 };
        uint32_t version = 0, lights = 0, triangles = 0, patches = 0;
        if (!aStream.read(magic, 4) || std::string(magic, 4) != std::string(cMagic, 4) || !HelperBinaryStream::read(aStream, version)
            || version != cVersion || !HelperBinaryStream::read(aStream, aHash) || !HelperBinaryStream::read(aStream, lights)
            || !HelperBinaryStream::read(aStream, triangles) || !HelperBinaryStream::read(aStream, patches))
        {
            return false;
        }
        aTriangleCount = triangles;
        aLightCount = lights;
        somePatches.clear();
        for (uint32_t p = 0; p < patches; p++)
        {
            DemoReceiverPatch patch;
            uint8_t kind = 0, flags = 0;
            uint32_t count = 0;
            if (!HelperBinaryStream::read(aStream, kind) || kind >= DemoReceiverPatch::KIND_COUNT || !HelperBinaryStream::read(aStream, flags)
                || !HelperBinaryStream::read(aStream, patch.polygon) || !HelperBinaryStream::read(aStream, patch.normal)
                || !HelperBinaryStream::read(aStream, count) || count > triangles)
            {
                return false;
            }
            patch.kind = DemoReceiverPatch::Kind(kind);
            patch.ground = (flags & 1) != 0;
            patch.oneSided = (flags & 2) != 0;
            patch.triangles.resize(count);
            for (size_t& t : patch.triangles)
            {
                uint32_t index = 0;
                if (!HelperBinaryStream::read(aStream, index) || index >= triangles)
                    return false;
                t = index;
            }
            somePatches.push_back(std::move(patch));
        }
        return true;
    }

    bool DemoBakeFile::readResult(std::istream& aRecord, DemoBakeEntry& anEntry)
    {
        uint8_t flags = 0;
        if (!HelperBinaryStream::read(aRecord, flags))
            return false;
        if ((flags & 1) != 0)
        {
            std::shared_ptr<VisibilitySplitTree> tree = std::make_shared<VisibilitySplitTree>();
            if (!tree->read(aRecord))
                return false;
            anEntry.tree = tree;
        }
        if ((flags & 2) != 0)
        {
            uint32_t count = 0;
            if (!HelperBinaryStream::read(aRecord, count) || count > (1u << 24))
                return false;
            anEntry.traces.resize(count);
            for (ShadowDiscontinuityTrace& trace : anEntry.traces)
            {
                uint8_t event = 0, containment = 0;
                if (!HelperBinaryStream::read(aRecord, event) || event > uint8_t(ShadowDiscontinuityArc::EE_COPLANAR)
                    || !HelperBinaryStream::read(aRecord, containment) || containment > uint8_t(ShadowDiscontinuityArc::INDETERMINATE)
                    || !HelperBinaryStream::read(aRecord, trace.mNormal) || !HelperBinaryStream::read(aRecord, trace.mPoints))
                {
                    return false;
                }
                trace.mEvent = ShadowDiscontinuityArc::Event(event);
                trace.mContainment = ShadowDiscontinuityArc::Containment(containment);
            }
        }
        return true;
    }

    DemoBakeFile::OpenResult DemoBakeFile::open(const std::string& aPath, uint64_t aHash, DemoBakedScene& aScene, bool aDiscard, std::string& aMessage)
    {
        std::error_code error;
        const std::filesystem::path path(aPath);
        if (aDiscard || !std::filesystem::exists(path, error))
        {
            if (path.has_parent_path())
                std::filesystem::create_directories(path.parent_path(), error);
            std::ofstream output(aPath, std::ios::binary | std::ios::trunc);
            writeHeader(output, aHash, aScene);
            output.flush();
            if (!output)
            {
                aMessage = "cannot write the bake file " + aPath;
                return DAMAGED;
            }
            aMessage = "new bake file " + aPath;
            return CREATED;
        }

        std::ifstream input(aPath, std::ios::binary);
        uint64_t hash = 0;
        std::vector<DemoReceiverPatch> patches;
        size_t triangles = 0, lights = 0;
        if (!readHeader(input, hash, patches, triangles, lights))
        {
            aMessage = "not a bake file of this version: " + aPath;
            return DAMAGED;
        }
        if (hash != aHash)
        {
            aMessage = "the bake file was made for other settings (scene, light, grouping or solver): " + aPath;
            return STALE;
        }
        if (patches.size() != aScene.getPatches().size() || triangles != aScene.getTrianglePatches().size() || lights != aScene.getLightCount())
        {
            aMessage = "the patch table of the bake file differs from the scene: " + aPath;
            return DAMAGED;
        }

        // the records, up to the last complete one
        std::streamoff good = input.tellg();
        size_t records = 0;
        while (true)
        {
            uint32_t length = 0;
            if (!HelperBinaryStream::read(input, length) || length > cMaximumRecord)
                break;
            std::string bytes(length, '\0');
            if (!input.read(&bytes[0], length))
                break;
            std::istringstream record(bytes, std::ios::binary);
            uint32_t patch = 0, light = 0;
            uint8_t side = 0, status = 0;
            DemoBakeEntry entry;
            if (!HelperBinaryStream::read(record, patch) || !HelperBinaryStream::read(record, light) || !HelperBinaryStream::read(record, side)
                || !HelperBinaryStream::read(record, status) || !HelperBinaryStream::read(record, entry.seconds) || patch >= patches.size()
                || light >= lights || side >= DemoBakedScene::SIDE_COUNT
                || status == uint8_t(DemoBakeStatus::PENDING) || status >= uint8_t(DemoBakeStatus::COUNT))
            {
                break;
            }
            entry.status = DemoBakeStatus(status);
            if (entry.status == DemoBakeStatus::TREE && !readResult(record, entry))
                break;
            aScene.setEntry(light, patch, side, entry);
            good = input.tellg();
            records++;
        }
        input.close();
        if (std::filesystem::file_size(path, error) > uintmax_t(good))
        {
            std::filesystem::resize_file(path, uintmax_t(good), error);
            aMessage = "bake resumed, " + std::to_string(records) + " records (a truncated record cut off)";
        }
        else
        {
            aMessage = "bake resumed, " + std::to_string(records) + " records";
        }
        return RESUMED;
    }

    void DemoBakeFile::writeRecord(std::ostream& anOutput, size_t aPatch, size_t aLight, size_t aSide, const DemoBakeEntry& anEntry)
    {
        std::ostringstream record(std::ios::binary);
        HelperBinaryStream::write(record, uint32_t(aPatch));
        HelperBinaryStream::write(record, uint32_t(aLight));
        HelperBinaryStream::write(record, uint8_t(aSide));
        HelperBinaryStream::write(record, uint8_t(anEntry.status));
        HelperBinaryStream::write(record, anEntry.seconds);
        if (anEntry.status == DemoBakeStatus::TREE)
        {
            const bool tree = anEntry.tree != nullptr;
            const bool arcs = !anEntry.traces.empty();
            HelperBinaryStream::write(record, uint8_t((tree ? 1 : 0) | (arcs ? 2 : 0)));
            if (tree)
                anEntry.tree->write(record);
            if (arcs)
            {
                HelperBinaryStream::write(record, uint32_t(anEntry.traces.size()));
                for (const ShadowDiscontinuityTrace& trace : anEntry.traces)
                {
                    HelperBinaryStream::write(record, uint8_t(trace.mEvent));
                    HelperBinaryStream::write(record, uint8_t(trace.mContainment));
                    HelperBinaryStream::write(record, trace.mNormal);
                    HelperBinaryStream::write(record, trace.mPoints);
                }
            }
        }
        const std::string bytes = record.str();
        HelperBinaryStream::write(anOutput, uint32_t(bytes.size()));
        anOutput.write(bytes.data(), std::streamsize(bytes.size()));
    }

    bool DemoBakeFile::append(const std::string& aPath, size_t aPatch, size_t aLight, size_t aSide, const DemoBakeEntry& anEntry)
    {
        std::ofstream output(aPath, std::ios::binary | std::ios::app);
        writeRecord(output, aPatch, aLight, aSide, anEntry);
        output.flush();
        return bool(output);
    }

    bool DemoBakeFile::rewrite(const std::string& aPath, uint64_t aHash, const DemoBakedScene& aScene)
    {
        const std::string path = aPath + ".tmp";
        std::error_code error;
        bool written = false;
        {
            std::ofstream output(path, std::ios::binary | std::ios::trunc);
            writeHeader(output, aHash, aScene);
            for (size_t p = 0; p < aScene.getPatches().size() && output; p++)
            {
                for (size_t light = 0; light < aScene.getLightCount(p); light++)
                {
                    for (size_t side = 0; side < DemoBakedScene::SIDE_COUNT; side++)
                    {
                        if (aScene.getEntryStatus(light, p, side) != DemoBakeStatus::PENDING)
                            writeRecord(output, p, light, side, aScene.getEntry(light, p, side));
                    }
                }
            }
            output.flush();
            written = bool(output);
        }
        if (written)
            std::filesystem::rename(path, aPath, error);
        if (!written || error)
        {
            std::filesystem::remove(path, error);
            return false;
        }
        return true;
    }
}
