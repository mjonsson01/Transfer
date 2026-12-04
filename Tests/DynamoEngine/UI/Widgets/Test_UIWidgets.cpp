// File: Tests/DynamoEngine/UI/Widgets/Test_UIWidgets.cpp

// Test Framework Imports
#include <gtest/gtest.h>

// Custom Imports
#include "DynamoEngine/Rendering/FontAtlas.hpp"
#include "DynamoEngine/UI/UIGeometryBuilder.hpp"
#include "DynamoEngine/UI/UIRoot.hpp"
#include "DynamoEngine/UI/Widgets/UIButton.hpp"
#include "DynamoEngine/UI/Widgets/UIDropdown.hpp"
#include "DynamoEngine/UI/Widgets/UILabel.hpp"
#include "DynamoEngine/UI/Widgets/UIRow.hpp"
#include "DynamoEngine/UI/Widgets/UISlider.hpp"

// Standard Library Imports
#include <memory>
#include <string>
#include <utility>
#include <vector>

using namespace DynamoEngine;

// --------- HELPERS --------- //

// The first vertex's red channel: enough to tell which background color a button or knob drew with
float firstVertexRed(const UIElement& element)
{
    std::vector<UIVertex> vertices;
    FontAtlas empty_atlas;
    UIGeometryBuilder builder(vertices, empty_atlas);
    element.draw(builder);
    return vertices.empty() ? -1.0f : vertices[0].r;
}

// A slider draws its track first (vertices 0-5), then its knob (vertices 6-11): this is the knob's red channel
float knobRed(const UISlider& slider)
{
    std::vector<UIVertex> vertices;
    FontAtlas empty_atlas;
    UIGeometryBuilder builder(vertices, empty_atlas);
    slider.draw(builder);
    return vertices.size() < 12 ? -1.0f : vertices[6].r;
}

// --------- SOUND --------- //

TEST(UISound, RequestsTravelUpToTheRootHandler)
{
    UIRoot root;
    std::vector<UISound> sounds_heard;
    root.setSoundHandler([&sounds_heard](UISound sound) { sounds_heard.push_back(sound); });

    UIElement& panel = root.addChild(std::make_unique<UIElement>());
    UIElement& deep_child = panel.addChild(std::make_unique<UIElement>());
    deep_child.requestSound(UISound::SpecialClick);

    EXPECT_EQ(sounds_heard, (std::vector<UISound>{UISound::SpecialClick}));
}

TEST(UISound, NoHandlerMeansSilence)
{
    UIRoot root; // no handler set
    UIElement& child = root.addChild(std::make_unique<UIElement>());
    child.requestSound(UISound::SpecialClick); // must simply do nothing
    SUCCEED();
}

// --------- LABEL --------- //

TEST(UILabel, TextSourceRefreshesTheTextEveryUpdate)
{
    int frames = 0;
    UILabel label("start");
    label.setTextSource([&frames]() { return "frame " + std::to_string(frames); });

    frames = 7;
    label.update(0.016f);
    EXPECT_EQ(label.text(), "frame 7");
}

// --------- BUTTON --------- //

class UIButtonTest : public ::testing::Test
{
  protected:
    void SetUp() override
    {
        root.setSoundHandler([this](UISound sound) { sounds_heard.push_back(sound); });
        auto new_button = std::make_unique<UIButton>("Resume");
        new_button->setOnClick([this]() { clicks += 1; });
        button = static_cast<UIButton*>(&root.addChild(std::move(new_button)));
    }

    UIRoot root;
    UIButton* button = nullptr;
    int clicks = 0;
    std::vector<UISound> sounds_heard;
};

TEST_F(UIButtonTest, ReleaseInsideClicksAndPlaysTheClickSound)
{
    EXPECT_TRUE(button->onMousePressed({0.0f, 0.0f})); // buttons always take the press
    button->onMouseReleased({0.0f, 0.0f}, /*released_inside=*/true);

    EXPECT_EQ(clicks, 1);
    EXPECT_EQ(sounds_heard, (std::vector<UISound>{UISound::SpecialClick}));
}

TEST_F(UIButtonTest, ReleaseOutsideCancelsTheClick)
{
    button->onMousePressed({0.0f, 0.0f});
    button->onMouseReleased({900.0f, 900.0f}, /*released_inside=*/false);

    EXPECT_EQ(clicks, 0);
    EXPECT_TRUE(sounds_heard.empty());
}

TEST_F(UIButtonTest, DarkensWhenHoveredAndMoreWhenHeld)
{
    const float normal = firstVertexRed(*button);
    button->onMouseEntered();
    const float hovered = firstVertexRed(*button);
    button->onMousePressed({0.0f, 0.0f});
    const float held = firstVertexRed(*button);

    EXPECT_LT(hovered, normal);
    EXPECT_LT(held, hovered);
}

TEST(UIButton, ButtonWithoutAnActionIsSafeToClick)
{
    UIButton button("Nothing");
    button.onMousePressed({0.0f, 0.0f});
    button.onMouseReleased({0.0f, 0.0f}, true);
    SUCCEED();
}

// --------- SLIDER --------- //

// A 220-wide slider at x 0: the knob is 20 wide, so it travels 200 points. Mouse at x = 10 + 200 * p puts
// the knob's center at position p.
class UISliderTest : public ::testing::Test
{
  protected:
    void SetUp() override
    {
        root.setSoundHandler([this](UISound sound) { sounds_heard.push_back(sound); });
        auto new_slider = std::make_unique<UISlider>("Speed", SliderMapping::linear(0.0, 2.0), 1.0);
        new_slider->setPlacement({.align = UIAlign::TopLeft, .size = {220.0f, 60.0f}, .margin = 0.0f});
        new_slider->setOnValueChanged([this](double value) { values_reported.push_back(value); });
        slider = static_cast<UISlider*>(&root.addChild(std::move(new_slider)));
        root.updateElements(0.016f);
    }

    static float mouseXForPosition(float position) { return 10.0f + 200.0f * position; }

    UIRoot root;
    UISlider* slider = nullptr;
    std::vector<double> values_reported;
    std::vector<UISound> sounds_heard;
};

TEST_F(UISliderTest, StartsAtItsStartingValue) { EXPECT_DOUBLE_EQ(slider->value(), 1.0); }

TEST_F(UISliderTest, PressingJumpsTheKnobAndReportsTheValue)
{
    EXPECT_TRUE(slider->onMousePressed({mouseXForPosition(0.25f), 10.0f}));
    EXPECT_NEAR(slider->value(), 0.5, 1e-6); // 25% of the way from 0 to 2
    ASSERT_EQ(values_reported.size(), 1u);
    EXPECT_NEAR(values_reported[0], 0.5, 1e-6);
}

TEST_F(UISliderTest, DraggingPastTheEndsClamps)
{
    slider->onMouseDragged({-500.0f, 10.0f});
    EXPECT_DOUBLE_EQ(slider->value(), 0.0);
    slider->onMouseDragged({5000.0f, 10.0f});
    EXPECT_DOUBLE_EQ(slider->value(), 2.0);
}

TEST_F(UISliderTest, TickSoundPlaysWhenCrossingTickMarksOnly)
{
    slider->onMouseDragged({mouseXForPosition(0.5f), 10.0f}); // same spot as the starting value: no tick
    EXPECT_TRUE(sounds_heard.empty());

    slider->onMouseDragged({mouseXForPosition(0.9f), 10.0f}); // moved to a different tick mark
    EXPECT_EQ(sounds_heard, (std::vector<UISound>{UISound::Tick}));
}

TEST_F(UISliderTest, SetValueMovesTheKnobWithoutReporting)
{
    slider->setValue(2.0);
    EXPECT_DOUBLE_EQ(slider->value(), 2.0);
    EXPECT_TRUE(values_reported.empty());
}

TEST_F(UISliderTest, KnobDarkensOnlyWhileTheCursorIsOnTheKnob)
{
    // Starting value 1.0 = position 0.5: the knob covers x 100-120, y 0-30
    const float normal = knobRed(*slider);

    slider->onMouseEntered();
    slider->onMouseHover({200.0f, 10.0f}); // on the slider, but away from the knob
    EXPECT_FLOAT_EQ(knobRed(*slider), normal);

    slider->onMouseHover({110.0f, 10.0f}); // on the knob
    EXPECT_LT(knobRed(*slider), normal);

    slider->onMouseHover({110.0f, 45.0f}); // below the knob, on the label
    EXPECT_FLOAT_EQ(knobRed(*slider), normal);

    slider->onMouseHover({110.0f, 10.0f});
    slider->onMouseExited(); // left the slider entirely
    EXPECT_FLOAT_EQ(knobRed(*slider), normal);
}

TEST_F(UISliderTest, KnobStaysDarkWhileDraggedEvenOffTheSlider)
{
    const float normal = knobRed(*slider);

    slider->onMousePressed({mouseXForPosition(0.2f), 10.0f});
    slider->onMouseExited(); // dragged off the slider
    EXPECT_LT(knobRed(*slider), normal);

    slider->onMouseReleased({900.0f, 900.0f}, /*released_inside=*/false);
    EXPECT_FLOAT_EQ(knobRed(*slider), normal);
}

TEST_F(UISliderTest, StepSnapsDraggedValues)
{
    slider->setStep(0.1, 1);
    slider->onMouseDragged({mouseXForPosition(0.37f), 10.0f}); // 0.74 before snapping
    EXPECT_EQ(slider->value(), 0.7); // exactly the double closest to 0.7, not 7 * 0.1
    ASSERT_FALSE(values_reported.empty());
    EXPECT_EQ(values_reported.back(), 0.7);
}

TEST_F(UISliderTest, StepSnapsSetValueAndTheStartingValue)
{
    slider->setValue(1.234);
    slider->setStep(0.1, 1);
    EXPECT_EQ(slider->value(), 1.2);
    slider->setValue(1.66);
    EXPECT_EQ(slider->value(), 1.7);
}

TEST_F(UISliderTest, DraggingWithinOneStepReportsNothingNew)
{
    slider->setStep(0.1, 1);
    slider->onMouseDragged({mouseXForPosition(0.36f), 10.0f}); // 0.72 -> 0.7
    slider->onMouseDragged({mouseXForPosition(0.37f), 10.0f}); // 0.74 -> 0.7 again
    EXPECT_EQ(values_reported, (std::vector<double>{0.7}));
}

TEST_F(UISliderTest, TextShowsTheChosenDecimals)
{
    EXPECT_EQ(slider->text(), "Speed: 1.000000"); // no step: std::to_string
    slider->setStep(0.1, 1);
    slider->setValue(1.5);
    EXPECT_EQ(slider->text(), "Speed: 1.5");
}

TEST(SliderMapping, LinearGoesBothWays)
{
    SliderMapping mapping = SliderMapping::linear(-10.0, 30.0);
    EXPECT_DOUBLE_EQ(mapping.to_value(0.0), -10.0);
    EXPECT_DOUBLE_EQ(mapping.to_value(1.0), 30.0);
    EXPECT_DOUBLE_EQ(mapping.to_position(10.0), 0.5);
}

// --------- ROW / COLUMN --------- //

std::unique_ptr<UIElement> boxOfSize(Vector2F size)
{
    auto box = std::make_unique<UIElement>();
    box->setPlacement({.align = UIAlign::TopLeft, .size = size, .margin = 0.0f});
    return box;
}

TEST(UIRow, SizesToItsChildrenAndLinesThemUp)
{
    UIRoot root; // 1280 x 720
    auto row = std::make_unique<UIRow>(/*spacing=*/10.0f);
    row->setPlacement({.align = UIAlign::BottomCenter, .margin = 40.0f});
    UIElement& first = row->addChild(boxOfSize({100.0f, 30.0f}));
    UIElement& second = row->addChild(boxOfSize({50.0f, 60.0f}));
    UIElement& added_row = root.addChild(std::move(row));

    root.updateElements(0.016f);

    // Row: 100 + 10 + 50 = 160 wide, 60 tall, bottom-center 40 up -> x = 640 - 80 = 560, y = 720 - 60 - 40 = 620
    EXPECT_FLOAT_EQ(added_row.rect().x, 560.0f);
    EXPECT_FLOAT_EQ(added_row.rect().y, 620.0f);
    EXPECT_FLOAT_EQ(added_row.rect().w, 160.0f);
    EXPECT_FLOAT_EQ(added_row.rect().h, 60.0f);
    EXPECT_FLOAT_EQ(first.rect().x, 560.0f);
    EXPECT_FLOAT_EQ(second.rect().x, 670.0f); // 560 + 100 + 10
}

TEST(UIColumn, StacksChildrenTopToBottom)
{
    UIRoot root;
    auto column = std::make_unique<UIColumn>(/*spacing=*/5.0f);
    column->setPlacement({.align = UIAlign::TopLeft, .margin = 0.0f});
    UIElement& first = column->addChild(boxOfSize({80.0f, 20.0f}));
    UIElement& second = column->addChild(boxOfSize({120.0f, 20.0f}));
    UIElement& added_column = root.addChild(std::move(column));

    root.updateElements(0.016f);

    EXPECT_FLOAT_EQ(added_column.rect().w, 120.0f); // widest child
    EXPECT_FLOAT_EQ(added_column.rect().h, 45.0f);  // 20 + 5 + 20
    EXPECT_FLOAT_EQ(first.rect().y, 0.0f);
    EXPECT_FLOAT_EQ(second.rect().y, 25.0f);
}

// The spawn panel's shape: a row of sections, each section a column of a title over a row of boxes. Every container
// must be right on the very FIRST update, not a frame per nesting level later (UIElement::updateSize).
TEST(UIRow, NestedContainersAreRightAfterOneUpdate)
{
    UIRoot root; // 1280 x 720

    auto inner_row = std::make_unique<UIRow>(/*spacing=*/10.0f);
    UIElement& first_box = inner_row->addChild(boxOfSize({100.0f, 30.0f}));
    inner_row->addChild(boxOfSize({100.0f, 30.0f})); // inner row: 100 + 10 + 100 = 210 wide, 30 tall

    auto section = std::make_unique<UIColumn>(/*spacing=*/5.0f);
    section->addChild(boxOfSize({0.0f, 20.0f})); // a 20-tall title line (0 wide: the row sets the width)
    UIElement& added_inner_row = section->addChild(std::move(inner_row)); // section: 210 wide, 20 + 5 + 30 = 55 tall

    auto outer_row = std::make_unique<UIRow>(/*spacing=*/40.0f);
    outer_row->setPlacement({.align = UIAlign::BottomCenter, .margin = 20.0f});
    outer_row->addChild(std::move(section));
    outer_row->addChild(boxOfSize({50.0f, 55.0f})); // outer row: 210 + 40 + 50 = 300 wide, 55 tall
    UIElement& added_outer_row = root.addChild(std::move(outer_row));

    root.updateElements(0.016f); // ONE update

    // Outer row: bottom-center, 20 up -> x = 640 - 150 = 490, y = 720 - 55 - 20 = 645
    EXPECT_FLOAT_EQ(added_outer_row.rect().w, 300.0f);
    EXPECT_FLOAT_EQ(added_outer_row.rect().h, 55.0f);
    EXPECT_FLOAT_EQ(added_outer_row.rect().x, 490.0f);
    EXPECT_FLOAT_EQ(added_outer_row.rect().y, 645.0f);

    // Inner row: under the title and the gap -> y = 645 + 20 + 5 = 670, and its first box at the outer row's left edge
    EXPECT_FLOAT_EQ(added_inner_row.rect().w, 210.0f);
    EXPECT_FLOAT_EQ(added_inner_row.rect().y, 670.0f);
    EXPECT_FLOAT_EQ(first_box.rect().x, 490.0f);
    EXPECT_FLOAT_EQ(first_box.rect().y, 670.0f);
}

// --- Dropdown --- //

// A 200 x 40 dropdown at the top-left: the button covers y 0-40, and option row i covers y 40(i+1) to 40(i+2)
class UIDropdownTest : public ::testing::Test
{
  protected:
    void SetUp() override
    {
        root.setSoundHandler([this](UISound sound) { sounds_heard.push_back(sound); });
        auto new_dropdown = std::make_unique<UIDropdown>(
            "Visor", std::vector<std::string>{"Realistic", "Mass", "Charge", "Temperature"});
        new_dropdown->setPlacement({.align = UIAlign::TopLeft, .size = {200.0f, 40.0f}});
        new_dropdown->setOnOptionChosen([this](int option_index) { options_chosen.push_back(option_index); });
        dropdown = static_cast<UIDropdown*>(&root.addChild(std::move(new_dropdown)));
        root.updateElements(0.016f); // lay it out, so m_rect is real
    }

    // The middle of option row `option_index`
    static Vector2F onOption(int option_index)
    {
        return {100.0f, (40.0f * static_cast<float>(option_index + 1)) + 20.0f};
    }

    static constexpr Vector2F ON_BUTTON = {100.0f, 20.0f};
    static constexpr Vector2F FAR_AWAY = {900.0f, 600.0f};

    UIRoot root;
    UIDropdown* dropdown = nullptr;
    std::vector<int> options_chosen;   // every index the chosen-action reported
    std::vector<UISound> sounds_heard; // every UI sound that reached the root
};

TEST_F(UIDropdownTest, StartsClosedOnTheFirstOption)
{
    EXPECT_FALSE(dropdown->isOpen());
    EXPECT_EQ(dropdown->selectedOption(), 0);
    EXPECT_FALSE(dropdown->containsPoint(FAR_AWAY)); // closed: only the button is clickable
}

TEST_F(UIDropdownTest, PressingTheButtonOpensTheListWithAClick)
{
    EXPECT_TRUE(dropdown->onMousePressed(ON_BUTTON));
    EXPECT_TRUE(dropdown->isOpen());
    EXPECT_EQ(sounds_heard, (std::vector<UISound>{UISound::StandardClick}));
}

TEST_F(UIDropdownTest, ChoosingADifferentOptionReportsItAndCloses)
{
    dropdown->onMousePressed(ON_BUTTON);
    dropdown->onMousePressed(onOption(1));
    EXPECT_EQ(dropdown->selectedOption(), 1);
    EXPECT_EQ(options_chosen, (std::vector<int>{1}));
    EXPECT_FALSE(dropdown->isOpen());
}

TEST_F(UIDropdownTest, RechoosingTheCurrentOptionClosesWithoutReporting)
{
    dropdown->onMousePressed(ON_BUTTON);
    EXPECT_TRUE(dropdown->isOpen());
    dropdown->onMousePressed(onOption(0));
    EXPECT_EQ(dropdown->selectedOption(), 0);
    EXPECT_EQ(options_chosen, (std::vector<int>{}));
    EXPECT_EQ(sounds_heard,
              (std::vector<UISound>{UISound::StandardClick, UISound::StandardClick})); // open + re-choose both click
    EXPECT_FALSE(dropdown->isOpen());
}

TEST_F(UIDropdownTest, PressingOutsideClosesAndStillTakesThePress)
{
    dropdown->onMousePressed(ON_BUTTON);
    EXPECT_TRUE(dropdown->containsPoint(FAR_AWAY));
    EXPECT_FALSE(dropdown->UIElement::containsPoint(FAR_AWAY));
    dropdown->onMousePressed(FAR_AWAY);
    EXPECT_EQ(sounds_heard, (std::vector<UISound>{UISound::StandardClick})); // just a click from the open
    EXPECT_FALSE(dropdown->isOpen());
}

TEST_F(UIDropdownTest, SelectionSourceDecidesWhatIsShown)
{
    int current_view = 3;
    dropdown->setSelectionSource([&current_view]() { return current_view; });
    root.updateElements(0.016f);
    EXPECT_EQ(dropdown->selectedOption(), 3);

    current_view = 1;
    root.updateElements(0.016f);
    EXPECT_EQ(dropdown->selectedOption(), 1);
}

TEST_F(UIDropdownTest, OpeningUpStacksTheOptionsAboveTheButton)
{
    // Moved 200 in from the corner: the button covers y 200-240, option row i covers the 40 above 200 - 40i
    dropdown->setPlacement({.align = UIAlign::TopLeft, .size = {200.0f, 40.0f}, .margin = 200.0f});
    dropdown->setOpenDirection(DropdownDirection::Up);
    root.updateElements(0.016f);
    const Vector2F on_button = {300.0f, 220.0f};
    const Vector2F on_option_2 = {300.0f, 200.0f - 40.0f * 3.0f + 20.0f};

    dropdown->onMousePressed(on_button);
    dropdown->onMousePressed(on_option_2);

    EXPECT_EQ(options_chosen, (std::vector<int>{2}));
    EXPECT_FALSE(dropdown->isOpen());
}

TEST_F(UIDropdownTest, DrawsAboveEverythingElse)
{
    EXPECT_EQ(dropdown->layer(), UILayer::Overlay);

    // A button added AFTER the dropdown, sitting exactly where the open list will be
    auto later_button = std::make_unique<UIButton>("Behind");
    later_button->setPlacement({.align = UIAlign::TopLeft, .size = {200.0f, 200.0f}});
    root.addChild(std::move(later_button));
    root.updateElements(0.016f);

    dropdown->onMousePressed(ON_BUTTON); // open the list

    EXPECT_EQ(root.elementsInDrawOrder().back(), dropdown);  // drawn last = drawn on top
    EXPECT_EQ(root.topmostElementAt(onOption(0)), dropdown); // and it gets the press, not the button
}