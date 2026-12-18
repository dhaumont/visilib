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

#include "demo_file_browser.h"

#include <algorithm>
#include <fstream>
#include <system_error>

#include <imgui.h>
#include <misc/cpp/imgui_stdlib.h>

#include "external/json/json.hpp"
#include "demo_helper.h"

namespace fs = std::filesystem;

namespace visilibDemo
{
    bool DemoFileBrowser::list(const fs::path& aFolder, std::vector<Entry>& someEntries, std::string& anError)
    {
        someEntries.clear();
        anError.clear();
        std::error_code error;
        fs::directory_iterator it(aFolder, fs::directory_options::skip_permission_denied, error);
        if (error)
        {
            anError = aFolder.string() + ": " + error.message();
            return false;
        }
        std::vector<std::string> folders, files;
        for (const fs::directory_iterator end; it != end; it.increment(error))
        {
            if (error)
            {
                anError = aFolder.string() + ": " + error.message();
                break;
            }
            const std::string name = it->path().filename().string();
            if (name.empty() || name[0] == '.')
                continue;
            std::error_code statusError;
            if (it->is_directory(statusError))
                folders.push_back(name);
            else if (it->is_regular_file(statusError) && it->path().extension() == ".json")
                files.push_back(name);
        }
        std::sort(folders.begin(), folders.end());
        std::sort(files.begin(), files.end());
        for (const std::string& name : folders)
            someEntries.push_back({ name, true });
        for (const std::string& name : files)
            someEntries.push_back({ name, false });
        return anError.empty();
    }

    fs::path DemoFileBrowser::getParent(const fs::path& aFolder)
    {
        const fs::path folder = aFolder.lexically_normal();
        // "a/b/" has the parent "a/b": the trailing separator dropped first
        const fs::path trimmed = folder.has_filename() ? folder : folder.parent_path();
        if (trimmed == trimmed.root_path() || !trimmed.has_parent_path())
            return trimmed.root_path().empty() ? trimmed : trimmed.root_path();
        return trimmed.parent_path();
    }

    bool DemoFileBrowser::createFolder(const fs::path& aParent, const std::string& aName, fs::path& aCreated, std::string& anError)
    {
        anError.clear();
        if (aName.empty() || aName == "." || aName == ".." || aName.find_first_of("/\\") != std::string::npos)
        {
            anError = "not a folder name: '" + aName + "'";
            return false;
        }
        const fs::path path = aParent / aName;
        std::error_code error;
        if (fs::exists(path, error))
        {
            anError = aName + " already exists";
            return false;
        }
        if (!fs::create_directory(path, error))
        {
            anError = "could not create " + path.string() + (error ? ": " + error.message() : "");
            return false;
        }
        aCreated = path;
        return true;
    }

    std::string DemoFileBrowser::statePath()
    {
#ifdef DEMO_DATA_DIR
        return (fs::path(DEMO_DATA_DIR).parent_path() / ".browser_state.json").string();
#else
        return ".browser_state.json";
#endif
    }

    namespace
    {
        nlohmann::json readState()
        {
            std::ifstream input(DemoFileBrowser::statePath());
            if (!input.is_open())
                return nlohmann::json::object();
            nlohmann::json state = nlohmann::json::parse(input, nullptr, false);
            return state.is_object() ? state : nlohmann::json::object();
        }
    }

    DemoFileBrowser::DemoFileBrowser(const std::string& aKey, const std::string& aDefaultFolder)
        : mKey(aKey), mDefaultFolder(aDefaultFolder)
    {
        mFolder = aDefaultFolder;
        const nlohmann::json state = readState();
        if (state.contains(aKey) && state[aKey].is_string())
        {
            std::error_code error;
            const fs::path last = state[aKey].get<std::string>();
            if (fs::is_directory(last, error))
                mFolder = last;
        }
    }

    void DemoFileBrowser::remember() const
    {
        nlohmann::json state = readState();
        state[mKey] = mFolder.string();
        std::ofstream output(statePath());
        if (output.is_open())
            output << state.dump(2) << std::endl;
    }

    void DemoFileBrowser::enter(const fs::path& aFolder)
    {
        std::error_code error;
        fs::path folder = fs::absolute(aFolder, error);
        if (error)
            folder = aFolder;
        folder = folder.lexically_normal();
        if (!folder.has_filename() && folder != folder.root_path())
            folder = folder.parent_path();
        if (!fs::is_directory(folder, error))
        {
            mError = folder.string() + ": not a folder";
            mPathField = mFolder.string();
            return;
        }
        std::vector<Entry> entries;
        std::string listError;
        list(folder, entries, listError);
        mFolder = folder;
        mEntries = entries;
        mError = listError;
        mPathField = mFolder.string();
        mSelected = -1;
        mAskOverwrite = false;
    }

    void DemoFileBrowser::open(Mode aMode, const std::string& aTitle, const std::string& aFileName, bool anEditableName, bool aConfirmOverwrite)
    {
        mMode = aMode;
        mTitle = aTitle;
        mFileName = aFileName;
        mEditableName = anEditableName;
        mConfirmOverwrite = aConfirmOverwrite;
        mNewFolder.clear();
        std::error_code error;
        // the last folder, or the default one when it is gone
        enter(fs::is_directory(mFolder, error) ? mFolder : fs::path(mDefaultFolder));
        mOpenRequested = true;
    }

    std::string DemoFileBrowser::getSaveName() const
    {
        std::string name = mFileName;
        if (fs::path(name).extension() != ".json")
            name += ".json";
        return name;
    }

    bool DemoFileBrowser::draw(std::string& aChosenPath)
    {
        // the title is the popup's identifier: the folder after ### stays out of it
        const std::string popup = mTitle + "###DemoFileBrowser" + mKey;
        if (mOpenRequested)
        {
            ImGui::OpenPopup(popup.c_str());
            mOpenRequested = false;
        }
        bool chosen = false;
        ImGui::SetNextWindowSize(ImVec2(720, 0), ImGuiCond_Appearing);
        if (!ImGui::BeginPopupModal(popup.c_str(), NULL, ImGuiWindowFlags_AlwaysAutoResize))
            return false;

        // the path bar: Enter goes to the folder typed
        ImGui::SetNextItemWidth(640);
        if (ImGui::InputText("##path", &mPathField, ImGuiInputTextFlags_EnterReturnsTrue))
            enter(fs::path(mPathField));
        if (ImGui::Button(".."))
            enter(getParent(mFolder));
        ImGui::SameLine();
        if (ImGui::Button("Test cases"))
            enter(fs::path(DemoHelper::testCaseFolder()));
        ImGui::SameLine();
        if (ImGui::Button("Refresh"))
            enter(mFolder);

        // the list: the folders, entered with a double click, then the .json files
        fs::path enterFolder;
        int openFile = -1;
        if (ImGui::BeginListBox("##entries", ImVec2(700, 320)))
        {
            for (int i = 0; i < int(mEntries.size()); ++i)
            {
                const Entry& entry = mEntries[i];
                ImGui::PushID(i);
                if (entry.folder)
                {
                    const std::string label = "[dir] " + entry.name;
                    if (ImGui::Selectable(label.c_str(), mSelected == i, ImGuiSelectableFlags_AllowDoubleClick))
                    {
                        mSelected = i;
                        if (ImGui::IsMouseDoubleClicked(ImGuiMouseButton_Left))
                            enterFolder = mFolder / entry.name;
                    }
                }
                else if (mMode == OPEN)
                {
                    if (ImGui::Selectable(entry.name.c_str(), mSelected == i, ImGuiSelectableFlags_AllowDoubleClick))
                    {
                        mSelected = i;
                        if (ImGui::IsMouseDoubleClicked(ImGuiMouseButton_Left))
                            openFile = i;
                    }
                }
                else
                {
                    // the names taken: a click puts the name in the field when it is editable
                    ImGui::BeginDisabled(!mEditableName);
                    if (ImGui::Selectable(entry.name.c_str(), false))
                        mFileName = entry.name;
                    ImGui::EndDisabled();
                }
                ImGui::PopID();
            }
            if (mEntries.empty())
                ImGui::TextDisabled(mMode == OPEN ? "(no folder, no .json file)" : "(empty)");
            ImGui::EndListBox();
        }
        if (!enterFolder.empty())
            enter(enterFolder);
        if (!mError.empty())
            ImGui::TextColored(ImVec4(1.0f, 0.4f, 0.4f, 1.0f), "%s", mError.c_str());

        if (mMode == OPEN)
        {
            const bool isFile = mSelected >= 0 && mSelected < int(mEntries.size()) && !mEntries[mSelected].folder;
            ImGui::BeginDisabled(!isFile);
            if (ImGui::Button("Open") && isFile)
                openFile = mSelected;
            ImGui::EndDisabled();
            ImGui::SameLine();
            if (ImGui::Button("Cancel") || ImGui::IsKeyPressed(ImGuiKey_Escape))
                ImGui::CloseCurrentPopup();
            if (openFile >= 0 && openFile < int(mEntries.size()))
            {
                aChosenPath = (mFolder / mEntries[openFile].name).string();
                chosen = true;
            }
        }
        else
        {
            ImGui::SetNextItemWidth(560);
            if (ImGui::InputText("File name", &mFileName, mEditableName ? 0 : ImGuiInputTextFlags_ReadOnly))
                mAskOverwrite = false;
            ImGui::SetNextItemWidth(300);
            const bool create = ImGui::InputText("##newfolder", &mNewFolder, ImGuiInputTextFlags_EnterReturnsTrue);
            ImGui::SameLine();
            if (ImGui::Button("New folder") || create)
            {
                fs::path created;
                if (createFolder(mFolder, mNewFolder, created, mError))
                {
                    mNewFolder.clear();
                    enter(created);
                }
            }
            if (mAskOverwrite)
            {
                ImGui::TextColored(ImVec4(1.0f, 0.8f, 0.3f, 1.0f), "%s exists: overwrite?", getSaveName().c_str());
                ImGui::SameLine();
                if (ImGui::Button("Overwrite"))
                {
                    aChosenPath = mFolder.string();
                    chosen = true;
                }
                ImGui::SameLine();
                if (ImGui::Button("No"))
                    mAskOverwrite = false;
            }
            else
            {
                const bool named = !mFileName.empty();
                ImGui::BeginDisabled(!named);
                if (ImGui::Button("Save here") && named)
                {
                    std::error_code error;
                    if (mConfirmOverwrite && fs::exists(mFolder / getSaveName(), error))
                        mAskOverwrite = true;
                    else
                    {
                        aChosenPath = mFolder.string();
                        chosen = true;
                    }
                }
                ImGui::EndDisabled();
            }
            ImGui::SameLine();
            if (ImGui::Button("Cancel") || ImGui::IsKeyPressed(ImGuiKey_Escape))
                ImGui::CloseCurrentPopup();
            if (chosen)
                mFileName = getSaveName();
        }
        if (chosen)
        {
            remember();
            ImGui::CloseCurrentPopup();
        }
        ImGui::EndPopup();
        return chosen;
    }
}
